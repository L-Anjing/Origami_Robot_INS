#include "single_cell_eskf.h"
namespace origami
{
namespace
{
MatrixX qr_factor(const MatrixX& columns)
{
    Eigen::HouseholderQR<MatrixX> qr(columns.transpose());
    MatrixX upper =
        qr.matrixQR().topLeftCorner(columns.rows(), columns.rows()).triangularView<Eigen::Upper>();
    return upper.transpose();
}
} // namespace

SingleCellEskf::SingleCellEskf(const Json& c, const Json& g) : length(g.at("waist_length_m"))
{
    const auto& o = c.at("single_cell");
    sigma_position = o.at("position_std_m");
    sigma_distance = o.at("distance_std_m");
    gate2 = o.at("nis_limit_6d");
    gate3 = o.at("nis_limit_7d");
    if (length <= 1e-9 || sigma_position <= 0 || sigma_distance <= 0)
        throw std::invalid_argument("Invalid single-cell geometry/noise");
    for (int i = 0; i < 4; ++i)
    {
        nodes.emplace_back(c, true, true, false,
                           true); // existing midpoint-position integration, gyro-only attitude
        nodes.back().p = vector3(g.at("sensors")[i].at("p_W0_m"));
        auto q0 = g.at("sensors")[i].at("q_WI_xml_default_wxyz");
        nodes.back().attitude.q = Quaterniond(q0[0].get<double>(), q0[1].get<double>(),
                                              q0[2].get<double>(), q0[3].get<double>())
                                      .normalized();
        levers[i] = vector3(g.at("sensors")[i].at("pivot_lever_I_m"));
        P.block<15, 15>(15 * i, 15 * i) = nodes.back().P;
    }
    factor = P.llt().matrixL();
}
void SingleCellEskf::initialize_gyro_bias_variance(Scalar variance)
{
    if (!std::isfinite(variance) || variance <= 0)
        throw std::invalid_argument("Invalid calibrated gyro-bias variance");
    // Called immediately after stationary initialization, before propagation.
    // No acceleration-bias/tilt directions are declared calibrated here.
    for (int i = 0; i < 4; ++i)
        P.block<3, 3>(15 * i + 9, 15 * i + 9) = M3D::Identity() * variance;
    Eigen::LLT<MatrixX> decomposition(P);
    if (decomposition.info() != Eigen::Success)
        throw std::runtime_error("Invalid stationary calibration prior covariance");
    factor = decomposition.matrixL();
    for (int i = 0; i < 4; ++i)
        nodes[i].P = P.block<15, 15>(15 * i, 15 * i);
}
void SingleCellEskf::propagate(const std::array<V3D, 4>& w, const std::array<V3D, 4>& f, double dt)
{
    for (int i = 0; i < 4; ++i)
    {
        nodes[i].P = P.block<15, 15>(15 * i, 15 * i);
        nodes[i].propagate(w[i], f[i], dt);
    }
    MatrixX columns = MatrixX::Zero(60, 108);
    for (int i = 0; i < 4; ++i)
    {
        columns.block(15 * i, 0, 15, 60) = nodes[i].transition * factor.middleRows(15 * i, 15);
        columns.block(15 * i, 60 + 12 * i, 15, 12) =
            nodes[i].noise_mapping * nodes[i].noise_variance.cwiseSqrt().asDiagonal();
    }
    factor = qr_factor(columns);
    P.noalias() = factor * factor.transpose();
}
std::pair<VectorX, MatrixX> SingleCellEskf::constraint(bool distance) const
{
    int m = distance ? 7 : 6;
    VectorX h = VectorX::Zero(m);
    MatrixX H = MatrixX::Zero(m, 60);
    std::array<V3D, 4> pivot;
    std::array<M3D, 4> J;
    for (int i = 0; i < 4; ++i)
    {
        auto R = nodes[i].attitude.q.toRotationMatrix();
        pivot[i] = nodes[i].p + R * levers[i];
        J[i] = -R * skew(levers[i]);
    }
    for (int side = 0; side < 2; ++side)
    {
        int a = 2 * side, b = a + 1, r = 3 * side;
        h.segment<3>(r) = pivot[a] - pivot[b];
        H.block<3, 3>(r, 15 * a).setIdentity();
        H.block<3, 3>(r, 15 * b) = -M3D::Identity();
        H.block<3, 3>(r, 15 * a + 6) = J[a];
        H.block<3, 3>(r, 15 * b + 6) = -J[b];
    }
    if (distance)
    {
        V3D delta = pivot[2] - pivot[0];
        double d = delta.norm();
        if (d < 1e-9)
            throw std::domain_error(
                "Virtual pivot separation below 1 nm: undefined distance derivative");
        V3D u = delta / d;
        h[6] = d - length;
        H.block<1, 3>(6, 0) = -u.transpose();
        H.block<1, 3>(6, 30) = u.transpose();
        H.block<1, 3>(6, 6) = -u.transpose() * J[0];
        H.block<1, 3>(6, 36) = u.transpose() * J[2];
    }
    return {h, H};
}
void SingleCellEskf::inject(const VectorX& dx)
{
    MatrixX G = MatrixX::Identity(60, 60);
    for (int i = 0; i < 4; ++i)
    {
        auto d = dx.segment<15>(15 * i);
        auto& n = nodes[i];
        n.p += d.segment<3>(0);
        n.v += d.segment<3>(3);
        n.attitude.q = (n.attitude.q * increment(d.segment<3>(6))).normalized();
        n.bg += d.segment<3>(9);
        n.ba += d.segment<3>(12);
        G.block<3, 3>(15 * i + 6, 15 * i + 6) = right_jacobian(d.segment<3>(6));
    }
    factor = (G * factor).eval();
    P.noalias() = factor * factor.transpose();
}
bool SingleCellEskf::update(bool distance)
{
    std::pair<VectorX, MatrixX> c;
    try
    {
        c = constraint(distance);
    }
    catch (const std::domain_error&)
    {
        ++rejected;
        last_nis = INFINITY;
        return false;
    }
    auto& h = c.first;
    auto& H = c.second;
    int m = h.size();
    VectorX variance = VectorX::Constant(m, sigma_position * sigma_position);
    if (distance)
        variance[6] = sigma_distance * sigma_distance;
    MatrixX U = H * factor, HP = U * factor.transpose(), S = U * U.transpose();
    S.diagonal() += variance;
    Eigen::LDLT<MatrixX> solver(S);
    last_nis =
        solver.info() == Eigen::Success && solver.isPositive() ? h.dot(solver.solve(h)) : INFINITY;
    if (!std::isfinite(last_nis) || last_nis > (distance ? gate3 : gate2))
    {
        ++rejected;
        return false;
    }
    MatrixX K = solver.solve(HP).transpose();
    VectorX dx = -K * h;
    MatrixX columns(60, 60 + m);
    columns.leftCols(60) = factor - K * U;
    columns.rightCols(m) = K * variance.cwiseSqrt().asDiagonal();
    factor = qr_factor(columns);
    P.noalias() = factor * factor.transpose();
    inject(dx);
    if (!P.allFinite() || !dx.allFinite())
        throw std::runtime_error("Nonfinite single-cell update");
    ++accepted;
    return true;
}
} // namespace origami
