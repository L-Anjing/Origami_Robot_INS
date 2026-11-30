#include "multi_imu_eskf.h"
#include "multi_imu_fusion.h"
#include "preprocess.h"
#include <Eigen/Sparse>
#include <chrono>
#include <limits>
#include "../embedded/include/state_coordinates.h"
namespace origami
{
namespace
{
using Clock = std::chrono::steady_clock;
MatrixX qr_factor(const MatrixX& columns)
{
    Eigen::HouseholderQR<MatrixX> qr(columns.transpose());
    MatrixX upper = qr.matrixQR().topLeftCorner(columns.rows(), columns.rows()).template triangularView<Eigen::Upper>();
    return upper.transpose();
}
Scalar seconds(Clock::time_point t)
{
    return std::chrono::duration<Scalar>(Clock::now() - t).count();
}
} // namespace
Json normalize_multi_imu_config(const Json& input)
{
    Json c = input;
    auto& options = c.at("joint_filter");
    if (options.contains("imu_count"))
    {
        const auto& value = options.at("imu_count");
        if (!value.is_number_integer() || value.get<Scalar>() < 1 || value.get<Scalar>() > 6)
            throw std::invalid_argument("joint_filter.imu_count must be an integer in [1, 6]");
        int count = value.get<int>();
        options["participating_imus"] = Json::array();
        for (int i = 0; i < count; ++i)
            options["participating_imus"].push_back(i);
        if (!options.contains("compact_prefix_state"))
            options["compact_prefix_state"] = true;
    }
    return c;
}
MultiImuEskf::MultiImuEskf(const Json& input, const Model& model)
    : config_(normalize_multi_imu_config(input)), model_(model),
      shape_state_(config_.at("joint_filter").value("enable_shape_state", false))
{
    const auto& c = config_;
    const auto& options = c.at("joint_filter");
    if (options.value("enable_joint_velocity_constraint", false) ||
        options.value("enable_contact_update", false))
        throw std::invalid_argument(
            "Velocity/contact update requires a separately validated correlated measurement model");
    for (int i : options.at("participating_imus").get<std::vector<int>>())
    {
        if (i < 0 || i > 5 || selected_[i])
            throw std::invalid_argument("Invalid participating IMU list");
        selected_[i] = true;
    }
    if (!selected_[0])
        throw std::invalid_argument("All comparisons require S0");
    if (shape_state_)
        for (bool selected : selected_)
            if (!selected)
                throw std::invalid_argument(
                    "D4 currently requires six IMUs; missing internal angles are not invented");
    // Optional compact prefix layout preserves the selected marginal of the full filter.
    if (options.value("compact_prefix_state", false))
    {
        node_count_ = options.at("participating_imus").size();
        for (int i = 0; i < 6; ++i)
            if (selected_[i] != (i < node_count_))
                throw std::invalid_argument("Compact layout requires contiguous S0..S(N-1)");
    }
    auto qv = c.at("initial_root_quaternion_wxyz");
    Quaterniond q(qv[0].get<Scalar>(), qv[1].get<Scalar>(), qv[2].get<Scalar>(),
                  qv[3].get<Scalar>());
    q.normalize();
    for (int j = 0; j < 5; ++j)
        angles[j] = c.at("initial_joint_angles_rad")[j];
    auto shape = forward_shape(model, q, angles);
    std::array<double, 5> rates;
    for (int j = 0; j < 5; ++j)
        rates[j] = c.at("initial_joint_rates_rad_s")[j];
    auto velocities = initial_node_velocities(
        model, shape, rates, q * vector3(c.at("initial_root_angular_velocity_rad_s")),
        vector3(c.at("initial_velocity_m_s")));
    for (int i = 0; i < node_count_; ++i)
    {
        nodes.emplace_back(c, true, false, false, !c.value("root_ahrs_feedback", false));
        nodes[i].p = vector3(c.at("robot").at("initial_root_W_m")) + shape.position[i];
        nodes[i].v = velocities[i];
        nodes[i].attitude.q = shape.rotation[i];
    }
    int n = shape_state_ ? 95 : 15 * node_count_;
    P = MatrixX::Zero(n, n);
    MatrixX B = MatrixX::Zero(n, 45);
    VectorX variance = VectorX::Zero(45);
    auto s = c.at("robot").at("eskf").at("initial_std");
    Scalar stds[] = {s.at("position_m"), s.at("velocity_m_s"),
                     s.at("attitude_deg").get<Scalar>() * pi / 180};
    for (int j = 0; j < 9; ++j)
        variance[j] = stds[j / 3] * stds[j / 3];
    for (int i = 0; i < node_count_; ++i)
    {
        B.block<3, 3>(15 * i, 0).setIdentity();
        B.block<3, 3>(15 * i, 6) = -q.toRotationMatrix() * skew(q.conjugate() * shape.position[i]);
        B.block<3, 3>(15 * i + 3, 3).setIdentity();
        B.block<3, 3>(15 * i + 6, 6) =
            shape.rotation[i].toRotationMatrix().transpose() * q.toRotationMatrix();
        B.block<6, 6>(15 * i + 9, 9 + 6 * i).setIdentity();
        for (int k = 0; k < 6; ++k)
        {
            Scalar sigma = s.at(k < 3 ? "gyro_bias_rad_s" : "accel_bias_m_s2");
            variance[9 + 6 * i + k] = sigma * sigma;
        }
    }
    P = B * variance.asDiagonal() * B.transpose();
    Scalar rho = c.at("noise").value("common_bias_correlation", 0.);
    if (rho < 0 || rho > 1)
        throw std::invalid_argument("Invalid common bias correlation");
    for (int i = 0; i < node_count_; ++i)
        for (int j = 0; j < node_count_; ++j)
            if (i != j)
                for (int k = 0; k < 6; ++k)
                    P(15 * i + 9 + k, 15 * j + 9 + k) = rho * variance[9 + 6 * i + k];
#ifdef ORIGAMI_FLOAT32
    const auto backend = options.value("numeric_backend", std::string("square_root"));
#else
    const auto backend = options.value("numeric_backend", std::string("legacy"));
#endif
    if(backend != "legacy" && backend != "scaled_joseph" && backend != "square_root")
        throw std::invalid_argument("Unknown numeric backend");
    scaled_ = backend != "legacy";
    square_root_ = backend == "square_root";
    scaled_ = scaled_ || square_root_;
    relative_frame_ = square_root_ && options.value("relative_error_frame", true);
    if (square_root_ && shape_state_) throw std::invalid_argument("Square-root backend currently supports D3b, not D4");
    scale_ = VectorX::Ones(n);
    for (int i = 0; i < node_count_; ++i)
        for (int k = 0; k < 15; ++k)
            scale_[15*i+k] = k < 9 ? stds[k/3] :
                s.at(k < 12 ? "gyro_bias_rad_s" : "accel_bias_m_s2").get<Scalar>();
    if (scaled_ && (scale_.array() <= 0).any())
        throw std::invalid_argument("State scales must be positive");
    if (scaled_) normalized_p_ = scale_.cwiseInverse().asDiagonal() * P * scale_.cwiseInverse().asDiagonal();
    if (square_root_)
    {
        MatrixX columns = MatrixX::Zero(n, std::max(n,51));
        columns.leftCols(45) = B * variance.cwiseSqrt().asDiagonal();
        for (int i=0;i<node_count_;++i)
            for(int k=0;k<6;++k)
            {
                columns(15*i+9+k,9+6*i+k) *= std::sqrt(Scalar(1)-rho);
                columns(15*i+9+k,45+k) = std::sqrt(rho*variance[9+6*i+k]);
            }
        columns = scale_.cwiseInverse().asDiagonal()*columns;
        if(relative_frame_) embedded::difference_rows(columns,node_count_);
        factor_ = qr_factor(columns);
        normalized_p_ = factor_*factor_.transpose();
        refresh_physical_covariance();
    }
    phi_ = MatrixX::Identity(n, n);
    process_noise_ = MatrixX::Zero(n, n);
    for (int i = 0; i < node_count_; ++i)
        nodes[i].P = P.block<15, 15>(15 * i, 15 * i);
    for (int j = 0; j < 5; ++j)
        if (selected_[model.joints[j].parent] && selected_[model.joints[j].child] &&
            hinge_position(nodes, model.joints[j], j, n).value.norm() >
                std::max(Scalar(1e-10), Scalar(8) * std::numeric_limits<Scalar>::epsilon()))
            throw std::runtime_error("Inconsistent initial hinge geometry");
}
void MultiImuEskf::refresh_physical_covariance()
{
    if(relative_frame_){MatrixX physical=factor_;embedded::common_rows(physical,node_count_);physical=scale_.asDiagonal()*physical;P.noalias()=physical*physical.transpose();}
    else P=scale_.asDiagonal()*normalized_p_*scale_.asDiagonal();
}
void MultiImuEskf::propagate(const ImuMeasurements& sample, Scalar dt)
{
    auto start = Clock::now();
    int n = P.rows();
    process_noise_.setZero();
    std::vector<Eigen::Triplet<Scalar>> entries;
    Eigen::Matrix<Scalar, 5, 72> angle_noise = Eigen::Matrix<Scalar, 5, 72>::Zero();
    for (int i = 0; i < node_count_; ++i)
    {
        if (!selected_[i])
        {
            for (int k = 0; k < 15; ++k)
                entries.emplace_back(15 * i + k, 15 * i + k, 1.);
            continue;
        }
        auto& state = nodes[i];
        state.P = P.block<15, 15>(15 * i, 15 * i);
        Sample in;
        in.force = sample.force[i];
        in.gyro = sample.gyro[i];
        bool valid =
            quality(in, config_.at("robot").at("quality"), config_.at("gravity_m_s2"), in.force);
        state.propagate(
            in.gyro, in.force, dt, valid,
            valid ? 1
                  : config_.at("robot").at("quality").at("impact_noise_multiplier").get<Scalar>());
        for (int r = 0; r < 15; ++r)
            for (int c = 0; c < 15; ++c)
                if (state.transition(r, c) != 0)
                    entries.emplace_back(15 * i + r, 15 * i + c, state.transition(r, c));
        process_noise_.block<15, 15>(15 * i, 15 * i) = state.process_noise;
    }
    if (shape_state_)
    {
        for (int j = 0; j < 5; ++j)
        {
            auto& h = model_.joints[j];
            auto& parent = nodes[h.parent];
            auto& child = nodes[h.child];
            // Bias values are unchanged by nominal propagation; use the same sensor sample once.
            angles[j] += (h.axis_child.dot(sample.gyro[h.child] - child.bg) -
                          h.axis_parent.dot(sample.gyro[h.parent] - parent.bg)) *
                         dt;
            entries.emplace_back(90 + j, 90 + j, 1.);
            for (int k = 0; k < 3; ++k)
            {
                entries.emplace_back(90 + j, 15 * h.parent + 9 + k, h.axis_parent[k] * dt);
                entries.emplace_back(90 + j, 15 * h.child + 9 + k, -h.axis_child[k] * dt);
                angle_noise(j, 12 * h.parent + k) = h.axis_parent[k];
                angle_noise(j, 12 * h.child + k) = -h.axis_child[k];
            }
        }
        // A single physical gyro noise column drives both node attitude and adjacent joint angles.
        for (int i = 0; i < node_count_; ++i)
        {
            auto A = angle_noise.block<5, 12>(0, 12 * i);
            auto diagonal = nodes[i].noise_variance.asDiagonal();
            process_noise_.block(90, 90, 5, 5) += A * diagonal * A.transpose();
            Eigen::Matrix<Scalar, 15, 5> cross = nodes[i].noise_mapping * diagonal * A.transpose();
            process_noise_.block(15 * i, 90, 15, 5) = cross;
            process_noise_.block(90, 15 * i, 5, 15) = cross.transpose();
        }
    }
    Scalar rho = config_.at("noise").value("common_bias_correlation", 0.);
    if (rho > 0)
        for (int i = 0; i < node_count_; ++i)
            for (int j = 0; j < node_count_; ++j)
                if (i != j && selected_[i] && selected_[j])
                {
                    Eigen::Matrix<Scalar, 6, 1> d;
                    for (int k = 0; k < 6; ++k)
                        d[k] = rho * std::sqrt(nodes[i].noise_variance[6 + k] *
                                               nodes[j].noise_variance[6 + k]);
                    process_noise_.block<15, 15>(15 * i, 15 * j) =
                        nodes[i].noise_mapping.rightCols<6>() * d.asDiagonal() *
                        nodes[j].noise_mapping.rightCols<6>().transpose();
                }
    Eigen::SparseMatrix<Scalar> phi(n, n);
    phi.setFromTriplets(entries.begin(), entries.end());
    if (scaled_)
    {
        MatrixX transition = scale_.cwiseInverse().asDiagonal() * MatrixX(phi) * scale_.asDiagonal();
        if(relative_frame_){embedded::common_columns(transition,node_count_);embedded::difference_rows(transition,node_count_);}
        if (square_root_)
        {
            MatrixX columns = MatrixX::Zero(n,n+12*node_count_+6);
            columns.leftCols(n).noalias() = transition * factor_;
            for(int i=0;i<node_count_;++i) if(selected_[i])
            {
                Eigen::Matrix<Scalar,15,12> noise = nodes[i].noise_mapping * nodes[i].noise_variance.cwiseSqrt().asDiagonal();
                columns.block(15*i,n+12*i,15,12) = noise;
                columns.block(15*i,n+12*i+6,15,6) *= std::sqrt(Scalar(1)-rho);
                columns.block(15*i,n+12*node_count_,15,6) = noise.rightCols(6)*std::sqrt(rho);
            }
            columns.rightCols(12*node_count_+6) = scale_.cwiseInverse().asDiagonal()*columns.rightCols(12*node_count_+6);
            if(relative_frame_)for(int i=1;i<node_count_;++i)columns.block(15*i,n,6,12*node_count_+6)-=columns.block(0,n,6,12*node_count_+6);
            factor_ = qr_factor(columns);
            normalized_p_.noalias() = factor_*factor_.transpose();
        }
        else
            normalized_p_ = (transition * normalized_p_ * transition.transpose()).eval() +
                scale_.cwiseInverse().asDiagonal() * process_noise_ * scale_.cwiseInverse().asDiagonal();
        normalized_p_ = (Scalar(.5) * (normalized_p_ + normalized_p_.transpose())).eval();
        refresh_physical_covariance();
    }
    else
    {
    MatrixX left = phi * P;
    P = (phi * left.transpose()).transpose().eval() + process_noise_;
    P = (.5 * (P + P.transpose())).eval();
    }
    phi_ = MatrixX(phi);
    for (int i = 0; i < node_count_; ++i)
        nodes[i].P = P.block<15, 15>(15 * i, 15 * i);
    ++sample_;
    runtime.propagation_s += seconds(start);
    ++runtime.propagation_count;
}
void MultiImuEskf::inject(const VectorX& dx)
{
    for (int i = 0; i < node_count_; ++i)
    {
        auto& state = nodes[i];
        state.p += dx.segment<3>(15 * i);
        state.v += dx.segment<3>(15 * i + 3);
        state.attitude.q = (state.attitude.q * increment(dx.segment<3>(15 * i + 6))).normalized();
        state.bg += dx.segment<3>(15 * i + 9);
        state.ba += dx.segment<3>(15 * i + 12);
    }
    if (shape_state_)
        for (int j = 0; j < 5; ++j)
            angles[j] += dx[90 + j];
    // Reset every orientation row and column, including all node-node and node-angle cross blocks.
    for (int i = 0; i < node_count_; ++i)
    {
        M3D J = right_jacobian(dx.segment<3>(15 * i + 6));
        if (scaled_)
        {
            if(square_root_) factor_.middleRows(15*i+6,3) = (J*factor_.middleRows(15*i+6,3)).eval();
            normalized_p_.middleRows(15*i+6,3) = (J * normalized_p_.middleRows(15*i+6,3)).eval();
            normalized_p_.middleCols(15*i+6,3) = (normalized_p_.middleCols(15*i+6,3) * J.transpose()).eval();
        }
        P.middleRows(15 * i + 6, 3) = (J * P.middleRows(15 * i + 6, 3)).eval();
        P.middleCols(15 * i + 6, 3) = (P.middleCols(15 * i + 6, 3) * J.transpose()).eval();
    }
    if (scaled_)
    {
        if(square_root_) normalized_p_.noalias() = factor_*factor_.transpose();
        normalized_p_ = (Scalar(.5)*(normalized_p_+normalized_p_.transpose())).eval();
        refresh_physical_covariance();
    }
    P = (.5 * (P + P.transpose())).eval();
    for (int i = 0; i < node_count_; ++i)
        nodes[i].P = P.block<15, 15>(15 * i, 15 * i);
}
void MultiImuEskf::update(Scalar time)
{
    auto start = Clock::now();
    last_innovations.clear();
    last_correction = VectorX::Zero(P.rows());
    const auto& option = config_.at("joint_filter");
    int n = P.rows();
    std::vector<Constraint> constraints;
    if (shape_state_)
        constraints = shape_constraints(nodes, model_, angles, n);
    else
        for (int j = 0; j < 5; ++j)
        {
            auto& h = model_.joints[j];
            if (!selected_[h.parent] || !selected_[h.child])
                continue;
            if (option.at("enable_joint_position_constraint").get<bool>())
                constraints.push_back(hinge_position(nodes, h, j, n));
            if (option.at("enable_joint_axis_constraint").get<bool>())
                constraints.push_back(hinge_axis(nodes, h, j, n));
        }
    int total = 0;
    std::vector<Constraint> accepted;
    std::vector<Scalar> sigmas;
    for (auto& c : constraints)
    {
        bool position = c.kind == "position" || c.kind == "shape_position";
        auto tic = Clock::now();
        Scalar sigma = option.at(position ? "position_std_m" : "axis_std_rad"),
               gate = option.at(c.value.size() == 2 ? "axis_nis_limit" : "position_nis_limit");
        if (!std::isfinite(sigma) || sigma <= 0)
            throw std::invalid_argument("Constraint standard deviations must be positive");
        Eigen::SparseMatrix<Scalar> H = c.H.sparseView();
        MatrixX measured = c.H;
        if (scaled_) measured = measured * scale_.asDiagonal();
        if(relative_frame_) embedded::common_columns(measured,node_count_);
        MatrixX HP = scaled_ ? MatrixX(measured * normalized_p_) : MatrixX(H * P);
        MatrixX S = scaled_ ? MatrixX(HP * measured.transpose()) : MatrixX(HP * H.transpose());
        if(square_root_){MatrixX U=measured*factor_;S.noalias()=U*U.transpose();}
        S.diagonal().array() += sigma * sigma;
        Eigen::LDLT<MatrixX> solve(S);
        if(solve.info()!=Eigen::Success || !solve.isPositive())
        {
            ++gate_solver_failures;
            if(first_solver_failure_time<0) first_solver_failure_time=time;
        }
        InnovationRecord record;
        record.time = time;
        record.kind = c.kind;
        record.joint = c.joint;
        record.innovation = -c.value;
        record.nis = solve.info() == Eigen::Success && solve.isPositive()
                         ? c.value.dot(solve.solve(c.value))
                         : INFINITY;
        record.accepted = std::isfinite(record.nis) && record.nis <= gate;
        if (c.kind == "axis")
        {
            auto& h = model_.joints[c.joint];
            if ((nodes[h.parent].attitude.q * h.axis_parent)
                    .dot(nodes[h.child].attitude.q * h.axis_child) < 0)
                record.accepted = false;
        }
        if (record.accepted)
        {
            total += c.value.size();
            accepted.push_back(c);
            sigmas.push_back(sigma);
        }
        last_innovations.push_back(record);
        if (position)
            runtime.position_update_s += seconds(tic);
        else
            runtime.axis_update_s += seconds(tic);
    }
    if (total)
    {
        MatrixX H = MatrixX::Zero(total, n);
        VectorX innovation(total), variance(total);
        int row = 0;
        for (size_t i = 0; i < accepted.size(); ++i)
        {
            int m = accepted[i].value.size();
            H.middleRows(row, m) = accepted[i].H;
            innovation.segment(row, m) = -accepted[i].value;
            variance.segment(row, m).setConstant(sigmas[i] * sigmas[i]);
            row += m;
        }
        if (scaled_) H = H * scale_.asDiagonal();
        if(relative_frame_) embedded::common_columns(H,node_count_);
        Eigen::SparseMatrix<Scalar> sparse = H.sparseView();
        MatrixX HP = sparse * (scaled_ ? normalized_p_ : P);
        MatrixX S = HP * sparse.transpose();
        MatrixX U;
        if(square_root_){U=H*factor_;S.noalias()=U*U.transpose();HP.noalias()=U*factor_.transpose();}
        S.diagonal() += variance;
        Eigen::LDLT<MatrixX> solve(S);
        if (solve.info() != Eigen::Success || !solve.isPositive())
            throw std::runtime_error("Invalid joint innovation covariance at t=" + std::to_string(time));
        MatrixX K = solve.solve(HP).transpose();
        VectorX dx = K * innovation;
        if(relative_frame_) embedded::common_rows(dx,node_count_);
        if (scaled_) dx = scale_.asDiagonal() * dx;
        last_correction = dx;
        // Factored Joseph: left=(I-KH)P; posterior=left(I-KH)^T+KRK^T.
        if (scaled_)
        {
            if(square_root_)
            {
                MatrixX columns(n,n+total);
                columns.leftCols(n) = factor_ - K*U;
                columns.rightCols(total) = K*variance.cwiseSqrt().asDiagonal();
                factor_ = qr_factor(columns);
                normalized_p_.noalias() = factor_*factor_.transpose();
            }
            else
            {
                MatrixX A = MatrixX::Identity(n,n) - K*H;
                normalized_p_ = (A*normalized_p_*A.transpose()).eval() + K*variance.asDiagonal()*K.transpose();
            }
            refresh_physical_covariance();
        }
        else
        {
        MatrixX left = P - K * HP;
#ifdef ORIGAMI_FLOAT32
        // Explicit Joseph products avoid cancellation of nearly equal covariance terms.
        const MatrixX reset = MatrixX::Identity(n, n) - K * H;
        P = reset * P * reset.transpose() + K * variance.asDiagonal() * K.transpose();
#else
        P = left - (sparse * left.transpose()).transpose() * K.transpose() +
            K * variance.asDiagonal() * K.transpose();
#endif
        }
        if (!P.allFinite() || !dx.allFinite())
            throw std::runtime_error("Nonfinite joint filter update");
        inject(dx);
        Scalar bias = 0;
        for (int i = 0; i < node_count_; ++i)
            bias += dx.segment<6>(15 * i + 9).squaredNorm();
        for (auto& record : last_innovations)
            if (record.accepted)
            {
                record.correction_norm = dx.norm();
                record.bias_change_norm = std::sqrt(bias);
            }
    }
    runtime.total_update_s += seconds(start);
    ++runtime.update_count;
}
MatrixX MultiImuEskf::covariance_factor() const
{
    if(!square_root_) return MatrixX();
    MatrixX physical=factor_;
    if(relative_frame_) embedded::common_rows(physical,node_count_);
    return scale_.asDiagonal()*physical;
}
Json MultiImuEskf::diagnostics() const
{
    Eigen::SelfAdjointEigenSolver<MatrixX> eig(P);
    if (eig.info() != Eigen::Success || !P.allFinite())
        throw std::runtime_error("Invalid global covariance");
    Scalar cross = 0, angular = 0;
    for (int i = 0; i < node_count_; ++i)
        for (int j = 0; j < node_count_; ++j)
            if (i != j)
                cross += P.block<15, 15>(15 * i, 15 * j).squaredNorm();
    if (shape_state_)
        angular = P.block(0, 90, 90, 5).norm();
    Scalar minimum = eig.eigenvalues().minCoeff();
    Scalar rounding_bound = square_root_ ? Scalar(4)*P.rows()*std::numeric_limits<Scalar>::epsilon()*P.cwiseAbs().rowwise().sum().maxCoeff() : Scalar(1e-8);
    if (minimum < -rounding_bound)
        throw std::runtime_error("Global covariance lost PSD");
    double certificate_min=std::numeric_limits<double>::quiet_NaN(),reconstruction=0;
    if(square_root_){Eigen::MatrixXd physical=covariance_factor().cast<double>();Eigen::MatrixXd certificate=physical*physical.transpose();Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> check(certificate);certificate_min=check.eigenvalues().minCoeff();reconstruction=(P.cast<double>()-certificate).norm();}
    return {{"dimension", P.rows()},
            {"symmetry_error", (P - P.transpose()).cwiseAbs().maxCoeff()},
            {"min_eigenvalue", minimum},
            {"psd_rounding_bound", rounding_bound},
            {"square_root", square_root_},
            {"relative_error_frame", relative_frame_},
            {"gate_solver_failures",gate_solver_failures},
            {"first_solver_failure_time", first_solver_failure_time},
            {"factor_min_eigenvalue", square_root_ ? Json(certificate_min) : Json(nullptr)},
            {"factor_reconstruction_frobenius", reconstruction},
            {"cross_node_covariance_norm", std::sqrt(cross)},
            {"node_joint_cross_covariance_norm", angular},
            {"position_std_m", std::sqrt(std::max<Scalar>(0., P.block<3, 3>(0, 0).trace()))}};
}
} // namespace origami
