#pragma once
#include "numeric_backend.h"
namespace origami::embedded
{
// H69 has three INS nodes 1,2,3. Two-IMU geometry has two INS nodes 0,1 (30 states).
// Minimal coordinates: 6 IMUs ->55 states; 2 IMUs ->23 states.
template <class T, int Count, bool Hybrid, int Navigation = 0> class ReducedFilter
{
    static_assert(Count == 2 || Count == 6, "Validated layouts are two or six IMUs");
    static_assert(Navigation == 0 || (Count == 6 && Hybrid && Navigation == 6),
                  "Only the full D3b reference may override the navigation block count");

  public:
    static constexpr int Full = Navigation ? Navigation : (Hybrid ? (Count == 6 ? 3 : 2) : 1);
    static constexpr int Angles = Hybrid ? (Count == 6 && Full == 3 ? 3 : 0) : Count - 1;
    static constexpr int Outer = Count - Full;
    static constexpr int Dimension = 15 * Full + 2 * Angles + 6 * Outer;
    static constexpr int Noise = 12 * Full + Angles + 6 * Outer;
    static constexpr int Observations = Hybrid ? (Full - 1) * 5 : 1;
    using Numeric = NumericBackend<T, Dimension, Noise, Observations>;
    using Square = typename Numeric::Square;
    using Vec = typename Numeric::Vector;
    Numeric numeric;
    Parameters<T, Count> params;
    std::array<Nav<T>, Full> full;
    std::array<T, Angles> theta{}, nu{};
    std::array<V3<T>, Outer> bg{}, ba{};

  private:
    Square transition_;
    Eigen::Matrix<T, Dimension, Noise> process_;
    Eigen::Matrix<T, 15, 15> local_phi_;
    Eigen::Matrix<T, 15, 12> local_noise_;
    typename Numeric::Observation H_;
    typename Numeric::Measurement residual_, variance_;
    double last_time_ = 0;
    static constexpr int angle_base() { return Hybrid ? 15 * Full : 9; }
    static int index(int node, int k)
    {
        if constexpr (Hybrid)
            return 15 * node + k;
        else
            return k < 9 ? k
                         : (k < 12 ? 9 + 2 * Angles + k - 9 : 9 + 2 * Angles + 3 * Count + k - 12);
    }
    static int gyro_index(int outer)
    {
        return Hybrid ? 15 * Full + 2 * Angles + 3 * outer : 9 + 2 * Angles + 3 * external(outer);
    }
    static int accel_index(int outer)
    {
        return Hybrid ? gyro_index(outer) + 3 * Outer : gyro_index(outer) + 3 * Count;
    }
    static int sensor(int i) { return Hybrid && Count == 6 && Full == 3 ? i + 1 : i; }
    static int external(int i)
    {
        return Hybrid && Count == 6 && Full == 3 ? (i == 0 ? 0 : i + 3) : i + 1;
    }
    static int joint(int i) { return Hybrid && Count == 6 && Full == 3 ? (i == 0 ? 0 : i + 2) : i; }
    void inject()
    {
        const Vec &dx = numeric.correction;
        for (int i = 0; i < Full; ++i)
        {
            auto &n = full[i];
            int o = 15 * i;
            n.p += dx.template segment<3>(o);
            n.v += dx.template segment<3>(o + 3);
            n.q = (n.q * exp<T>(dx.template segment<3>(o + 6))).normalized();
            n.bg += dx.template segment<3>(index(i, 9));
            n.ba += dx.template segment<3>(index(i, 12));
            numeric.attitude_reset(o + 6, dx.template segment<3>(o + 6));
        }
        for (int j = 0; j < Angles; ++j)
        {
            theta[j] += dx[angle_base() + j];
            nu[j] += dx[angle_base() + Angles + j];
        }
        for (int i = 0; i < Outer; ++i)
        {
            bg[i] += dx.template segment<3>(gyro_index(i));
            ba[i] += dx.template segment<3>(accel_index(i));
        }
    }

  public:
    bool initialize(const Parameters<T, Count> &p)
    {
        if (!p.root.p.allFinite() || !p.root.v.allFinite() || !p.root.q.coeffs().allFinite() ||
            p.root.q.norm() == T(0) || !std::isfinite(p.dt) || p.dt <= 0)
            return false;
        if (!std::isfinite(p.position_sigma) || p.position_sigma <= 0 ||
            !std::isfinite(p.axis_sigma) || p.axis_sigma <= 0 || !std::isfinite(p.position_gate) ||
            p.position_gate <= 0 || !std::isfinite(p.axis_gate) || p.axis_gate <= 0)
            return false;
        for (T s : p.prior_std)
            if (!std::isfinite(s) || s <= 0)
                return false;
        for (T d : p.density)
            if (!std::isfinite(d) || d < 0)
                return false;
        if (!std::isfinite(p.gravity) || p.gravity <= 0 || !std::isfinite(p.rate_walk) ||
            p.rate_walk < 0)
            return false;
        params = p;
        last_time_ = 0;
        std::array<Nav<T>, Count> all;
        all[0] = p.root;
        V3<T> w = V3<T>::Zero();
        for (int i = 0; i < Count - 1; ++i)
        {
            all[i + 1] = forward<T>(all[i], p.joints[i], p.theta[i], p.nu[i], w);
            w = relative<T>(p.joints[i], p.theta[i]).conjugate() * w + p.joints[i].axis * p.nu[i];
        }
        transition_.setZero();
        for (int i = 0; i < Full; ++i)
        {
            int si = sensor(i);
            full[i] = all[si];
            full[i].bg = p.bg[si];
            full[i].ba = p.ba[si];
            int o = 15 * i;
            transition_.template block<3, 3>(o, 0).setIdentity();
            transition_.template block<3, 3>(o, 6) =
                -p.root.q.toRotationMatrix() *
                skew<T>(p.root.q.conjugate() * (all[si].p - p.root.p));
            transition_.template block<3, 3>(o + 3, 3).setIdentity();
            transition_.template block<3, 3>(o + 6, 6).setIdentity();
            for (int k = 0; k < 6; ++k)
                transition_(index(i, 9 + k), 9 + 6 * si + k) = p.prior_std[k < 3 ? 3 : 4];
            for (int k = 0; k < 9; ++k)
                numeric.scale[o + k] = p.prior_std[k / 3];
            for (int k = 9; k < 15; ++k)
                numeric.scale[index(i, k)] = p.prior_std[k < 12 ? 3 : 4];
        }
        for (int k = 0; k < 9; ++k)
            transition_.col(k) *= p.prior_std[k / 3];
        for (int i = 0; i < Angles; ++i)
        {
            theta[i] = p.theta[joint(i)];
            nu[i] = p.nu[joint(i)];
            numeric.scale[angle_base() + i] = T(.1);
            numeric.scale[angle_base() + Angles + i] = T(1);
        }
        for (int i = 0; i < Outer; ++i)
        {
            int si = external(i);
            bg[i] = p.bg[si];
            ba[i] = p.ba[si];
            for (int k = 0; k < 3; ++k)
            {
                int g = gyro_index(i) + k, a = accel_index(i) + k;
                transition_(g, 9 + 6 * si + k) = p.prior_std[3];
                transition_(a, 9 + 6 * si + 3 + k) = p.prior_std[4];
                numeric.scale[g] = p.prior_std[3];
                numeric.scale[a] = p.prior_std[4];
            }
        }
        numeric.navigation_blocks = Full;
        numeric.initialize(transition_);
        return true;
    }
    bool step(const std::array<Imu<T>, Count> &m, double time, bool update_geometry)
    {
        T dt = T(time - last_time_);
        if (!std::isfinite(time) || dt <= 0 || std::abs(dt - params.dt) > params.dt * T(.05))
            return false;
        for (const auto &x : m)
            if (!x.gyro.allFinite() || !x.force.allFinite())
                return false;
        last_time_ = time;
        transition_.setIdentity();
        process_.setZero();
        for (int i = 0; i < Full; ++i)
        {
            T multiplier = m[sensor(i)].force.norm() <= params.impact_g * params.gravity &&
                                   m[sensor(i)].force.cwiseAbs().maxCoeff() <
                                       params.accel_range_g * params.gravity &&
                                   m[sensor(i)].gyro.cwiseAbs().maxCoeff() < params.gyro_range
                               ? T(1)
                               : params.impact_multiplier;
            mechanize<T>(full[i], m[sensor(i)], dt, params.gravity, local_phi_, local_noise_);
            for (int row = 0; row < 15; ++row)
            {
                for (int col = 0; col < 15; ++col)
                    transition_(index(i, row), index(i, col)) = local_phi_(row, col);
                for (int k = 0; k < 12; ++k)
                    process_(index(i, row), 12 * i + k) =
                        local_noise_(row, k) * params.density[k / 3] * std::sqrt(dt) * multiplier;
            }
        }
        for (int j = 0; j < Angles; ++j)
        {
            theta[j] += nu[j] * dt;
            int a = angle_base() + j, v = a + Angles;
            transition_(a, v) = dt;
            process_(v, 12 * Full + j) = params.rate_walk * std::sqrt(dt);
        }
        for (int i = 0; i < Outer; ++i)
            for (int k = 0; k < 3; ++k)
            {
                int a = gyro_index(i) + k;
                process_(a, 12 * Full + Angles + 6 * i + k) = params.density[2] * std::sqrt(dt);
                process_(accel_index(i) + k, 12 * Full + Angles + 6 * i + 3 + k) =
                    params.density[3] * std::sqrt(dt);
            }
        if (!numeric.propagate(transition_, process_))
            return false;
        if constexpr (Hybrid)
        {
            if (update_geometry && !geometry_update())
                return false;
        }
        return true;
    }
    bool geometry_update()
    {
        if constexpr (!Hybrid)
            return true;
        else
        {
            const int rows = (Full - 1) * 5;
            H_.resize(rows, Dimension);
            H_.setZero();
            residual_.resize(rows);
            variance_.resize(rows);
            std::array<bool, Full - 1> same_axis{};
            int r = 0;
            for (int i = 0; i < Full - 1; ++i)
            {
                auto &a = full[i];
                auto &b = full[i + 1];
                auto &j = params.joints[sensor(i)];
                M3<T> A = a.q.toRotationMatrix(), B = b.q.toRotationMatrix();
                V3<T> pos = a.p + A * j.parent_point - b.p - B * j.child_point;
                H_.template block<3, 3>(r, 15 * i).setIdentity();
                H_.template block<3, 3>(r, 15 * (i + 1)) = -M3<T>::Identity();
                H_.template block<3, 3>(r, 15 * i + 6) = -A * skew<T>(j.parent_point);
                H_.template block<3, 3>(r, 15 * (i + 1) + 6) = B * skew<T>(j.child_point);
                residual_.template segment<3>(r) = -pos;
                variance_.template segment<3>(r).setConstant(params.position_sigma *
                                                             params.position_sigma);
                r += 3;
                V3<T> parent_axis = j.rest * j.axis, wa = A * parent_axis, wb = B * j.axis,
                      seed = std::abs(wa.x()) < T(.8) ? V3<T>::UnitX() : V3<T>::UnitY();
                Eigen::Matrix<T, 3, 2> tangent;
                same_axis[i] = wa.dot(wb) >= T(0);
                tangent.col(0) = (seed - wa * wa.dot(seed)).normalized();
                tangent.col(1) = wa.cross(tangent.col(0));
                residual_.template segment<2>(r) = -tangent.transpose() * wa.cross(wb);
                H_.template block<2, 3>(r, 15 * i + 6) =
                    tangent.transpose() * skew<T>(wb) * A * skew<T>(parent_axis);
                H_.template block<2, 3>(r, 15 * (i + 1) + 6) =
                    -tangent.transpose() * skew<T>(wa) * B * skew<T>(j.axis);
                variance_.template segment<2>(r).setConstant(params.axis_sigma * params.axis_sigma);
                r += 2;
            }
            int accepted = 0;
            for (int start = 0; start < rows;)
            {
                int dim = start % 5 == 0 ? 3 : 2;
                T gate = dim == 3 ? params.position_gate : params.axis_gate;
                if ((dim == 3 || same_axis[start / 5]) &&
                    numeric.gate(H_.middleRows(start, dim), residual_.segment(start, dim),
                                 variance_.segment(start, dim), gate))
                {
                    if (accepted != start)
                        for (int row = 0; row < dim; ++row)
                        {
                            for (int col = 0; col < Dimension; ++col)
                                H_(accepted + row, col) = H_(start + row, col);
                            residual_[accepted + row] = residual_[start + row];
                            variance_[accepted + row] = variance_[start + row];
                        }
                    accepted += dim;
                }
                start += dim;
            }
            if (numeric.failures)
                return false;
            if (!accepted)
                return true;
            H_.conservativeResize(accepted, Dimension);
            residual_.conservativeResize(accepted);
            variance_.conservativeResize(accepted);
            if (!numeric.update(H_, residual_, variance_))
                return false;
            inject();
            return true;
        }
    }
    std::array<Nav<T>, Count> output(const std::array<Imu<T>, Count> &m) const
    {
        std::array<Nav<T>, Count> out;
        for (int i = 0; i < Full; ++i)
            out[sensor(i)] = full[i];
        if constexpr (Hybrid && Count == 6 && Full == 3)
        {
            out[0] = backward<T>(out[1], params.joints[0], theta[0], nu[0],
                                 V3<T>(m[1].gyro - out[1].bg));
            out[4] =
                forward<T>(out[3], params.joints[3], theta[1], nu[1], V3<T>(m[3].gyro - out[3].bg));
            auto r = relative<T>(params.joints[3], theta[1]);
            V3<T> w4 = r.conjugate() * (m[3].gyro - out[3].bg) + params.joints[3].axis * nu[1];
            out[5] = forward<T>(out[4], params.joints[4], theta[2], nu[2], w4);
        }
        else if constexpr (!Hybrid)
        {
            V3<T> w = m[0].gyro - full[0].bg;
            for (int i = 0; i < Count - 1; ++i)
            {
                out[i + 1] = forward<T>(out[i], params.joints[i], theta[i], nu[i], w);
                w = relative<T>(params.joints[i], theta[i]).conjugate() * w +
                    params.joints[i].axis * nu[i];
            }
        }
        for (int i = 0; i < Outer; ++i)
        {
            out[external(i)].bg = bg[i];
            out[external(i)].ba = ba[i];
        }
        return out;
    }
    // Covariance push-forward is an optional export, not an independent measurement.
    Output<T, Count> output_with_covariance(const std::array<Imu<T>, Count> &m)
    {
        Output<T, Count> result;
        result.nodes = output(m);
        const auto saved_full = full;
        const auto saved_theta = theta;
        const auto saved_nu = nu;
        const auto saved_bg = bg;
        const auto saved_ba = ba;
        auto restore = [&]()
        {
            full = saved_full;
            theta = saved_theta;
            nu = saved_nu;
            bg = saved_bg;
            ba = saved_ba;
        };
        auto perturb = [&](int k, T d)
        {
            for (int i = 0; i < Full; ++i)
                for (int j = 0; j < 15; ++j)
                    if (index(i, j) == k)
                    {
                        if (j < 3)
                            full[i].p[j] += d;
                        else if (j < 6)
                            full[i].v[j - 3] += d;
                        else if (j < 9)
                        {
                            V3<T> v = V3<T>::Zero();
                            v[j - 6] = d;
                            full[i].q = (full[i].q * exp<T>(v)).normalized();
                        }
                        else if (j < 12)
                            full[i].bg[j - 9] += d;
                        else
                            full[i].ba[j - 12] += d;
                        return;
                    }
            for (int j = 0; j < Angles; ++j)
            {
                if (k == angle_base() + j)
                {
                    theta[j] += d;
                    return;
                }
                if (k == angle_base() + Angles + j)
                {
                    nu[j] += d;
                    return;
                }
            }
            for (int i = 0; i < Outer; ++i)
                for (int j = 0; j < 3; ++j)
                {
                    if (k == gyro_index(i) + j)
                    {
                        bg[i][j] += d;
                        return;
                    }
                    if (k == accel_index(i) + j)
                    {
                        ba[i][j] += d;
                        return;
                    }
                }
        };
        const T eps = std::cbrt(std::numeric_limits<T>::epsilon());
        for (int node = 0; node < Count; ++node)
        {
            Eigen::Matrix<T, 3, Dimension> Jp, Jv, A;
            for (int k = 0; k < Dimension; ++k)
            {
                T h = eps * numeric.scale[k];
                perturb(k, h);
                auto plus = output(m)[node];
                restore();
                perturb(k, -h);
                auto minus = output(m)[node];
                restore();
                Jp.col(k) = (plus.p - minus.p) / (2 * h);
                Jv.col(k) = (plus.v - minus.v) / (2 * h);
            }
            A.noalias() = Jp * numeric.physical_factor();
            result.position_cov[node].noalias() = A * A.transpose();
            A.noalias() = Jv * numeric.physical_factor();
            result.velocity_cov[node].noalias() = A * A.transpose();
        }
        return result;
    }
    static constexpr int error_index(int node, int local)
    {
        return Hybrid ? 15 * node + local
                      : (local < 9 ? local
                                   : (local < 12 ? 9 + 2 * Angles + local - 9
                                                 : 9 + 2 * Angles + 3 * Count + local - 12));
    }
    static constexpr int theta_offset() { return angle_base(); }
    // Exposed residual/Jacobian for finite difference validation, not an additional update.
    const typename Numeric::Observation &last_geometry_jacobian() const { return H_; }
    const typename Numeric::Measurement &last_geometry_residual() const { return residual_; }
};
} // namespace origami::embedded
