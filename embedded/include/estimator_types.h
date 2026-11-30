#pragma once
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <array>
#include <cmath>
#include <limits>
namespace origami::embedded
{
template <class T> using V3 = Eigen::Matrix<T, 3, 1>;
template <class T> using M3 = Eigen::Matrix<T, 3, 3>;
template <class T> using Quat = Eigen::Quaternion<T>;
template <class T> M3<T> skew(const V3<T> &v)
{
    M3<T> s;
    s << 0, -v.z(), v.y(), v.z(), 0, -v.x(), -v.y(), v.x(), 0;
    return s;
}
template <class T> Quat<T> exp(const V3<T> &v)
{
    T a2 = v.squaredNorm(), w, s;
    if (a2 < std::sqrt(std::numeric_limits<T>::epsilon()))
    {
        w = 1 - a2 / 8 + a2 * a2 / 384;
        s = T(.5) - a2 / 48 + a2 * a2 / 3840;
    }
    else
    {
        T a = std::sqrt(a2);
        w = std::cos(a / 2);
        s = std::sin(a / 2) / a;
    }
    return Quat<T>(w, s * v.x(), s * v.y(), s * v.z());
}
template <class T> M3<T> right_jacobian(const V3<T> &v)
{
    T a2 = v.squaredNorm(), b, c;
    if (a2 < std::sqrt(std::numeric_limits<T>::epsilon()))
    {
        b = T(.5) - a2 / 24 + a2 * a2 / 720;
        c = T(1) / 6 - a2 / 120 + a2 * a2 / 5040;
    }
    else
    {
        T a = std::sqrt(a2);
        b = (1 - std::cos(a)) / a2;
        c = (a - std::sin(a)) / (a2 * a);
    }
    M3<T> s = skew(v);
    return M3<T>::Identity() - b * s + c * s * s;
}
template <class T> struct Imu
{
    V3<T> gyro = V3<T>::Zero(), force = V3<T>::Zero();
};
template <class T> struct Nav
{
    V3<T> p = V3<T>::Zero(), v = V3<T>::Zero(), bg = V3<T>::Zero(), ba = V3<T>::Zero();
    Quat<T> q = Quat<T>::Identity();
};
template <class T> struct Joint
{
    V3<T> parent_point = V3<T>::Zero(), child_point = V3<T>::Zero(), axis = V3<T>::UnitZ();
    Quat<T> rest = Quat<T>::Identity();
    T reference = 0;
};
template <class T, int Count = 6> struct Parameters
{
    T dt = T(.001), gravity = T(9.81), position_sigma = T(.001), axis_sigma = T(.01);
    T position_gate = T(16.27), axis_gate = T(13.82), rate_walk = T(1);
    T impact_g = T(3), accel_range_g = T(16), gyro_range = T(34.90658504),
      impact_multiplier = T(10);
    std::array<T, 5> prior_std{{T(.001), T(.05), T(.0174532925199433), T(.01), T(.1)}};
    std::array<T, 4> density{{T(.003), T(.05), T(.0001), T(.001)}};
    std::array<Joint<T>, Count - 1> joints;
    Nav<T> root;
    std::array<T, Count - 1> theta{}, nu{};
    std::array<V3<T>, Count> bg{}, ba{};
    Parameters()
    {
        bg.fill(V3<T>::Zero());
        ba.fill(V3<T>::Zero());
    }
};
template <class T, int Count = 6> struct Output
{
    std::array<Nav<T>, Count> nodes;
    std::array<M3<T>, Count> position_cov, velocity_cov;
};
template <class T> Quat<T> relative(const Joint<T> &j, T theta)
{
    return (j.rest * Quat<T>(Eigen::AngleAxis<T>(theta - j.reference, j.axis))).normalized();
}
template <class T>
Nav<T> forward(const Nav<T> &a, const Joint<T> &j, T theta, T nu, const V3<T> &wa)
{
    Nav<T> b;
    auto r = relative(j, theta);
    b.q = (a.q * r).normalized();
    V3<T> wb = r.conjugate() * wa + j.axis * nu;
    b.p = a.p + a.q * j.parent_point - b.q * j.child_point;
    b.v = a.v + a.q * wa.cross(j.parent_point) - b.q * wb.cross(j.child_point);
    return b;
}
template <class T>
Nav<T> backward(const Nav<T> &b, const Joint<T> &j, T theta, T nu, const V3<T> &wb)
{
    Nav<T> a;
    auto r = relative(j, theta);
    a.q = (b.q * r.conjugate()).normalized();
    V3<T> wa = r * (wb - j.axis * nu);
    a.p = b.p + b.q * j.child_point - a.q * j.parent_point;
    a.v = b.v + b.q * wb.cross(j.child_point) - a.q * wa.cross(j.parent_point);
    return a;
}
// Matches gyro-only, step-end D3b: attitude first, then velocity and position.
template <class T>
void mechanize(Nav<T> &x, const Imu<T> &m, T dt, T g, Eigen::Matrix<T, 15, 15> &phi,
               Eigen::Matrix<T, 15, 12> &G)
{
    V3<T> w = m.gyro - x.bg, f = m.force - x.ba;
    x.q = (x.q * exp<T>(w * dt)).normalized();
    M3<T> R = x.q.toRotationMatrix(), J = right_jacobian<T>(w * dt),
          A = exp<T>(w * dt).toRotationMatrix().transpose(), B = -J * dt, C = -R * skew<T>(f);
    V3<T> a = R * f + V3<T>(0, 0, -g);
    x.p += x.v * dt + a * dt * dt;
    x.v += a * dt;
    phi.setIdentity();
    phi.template block<3, 3>(0, 3) = M3<T>::Identity() * dt;
    phi.template block<3, 3>(6, 6) = A;
    phi.template block<3, 3>(6, 9) = B;
    phi.template block<3, 3>(3, 6) = C * A * dt;
    phi.template block<3, 3>(3, 9) = C * B * dt;
    phi.template block<3, 3>(3, 12) = -R * dt;
    phi.template block<3, 9>(0, 6) = phi.template block<3, 9>(3, 6) * dt;
    G.setZero();
    G.template block<3, 3>(6, 0) = -J;
    G.template block<3, 3>(3, 0) = -C * J * dt;
    G.template block<3, 3>(3, 3) = -R;
    G.template block<3, 6>(0, 0) = G.template block<3, 6>(3, 0) * dt;
    G.template block<3, 3>(9, 6).setIdentity();
    G.template block<3, 3>(12, 9).setIdentity();
}
} // namespace origami::embedded
