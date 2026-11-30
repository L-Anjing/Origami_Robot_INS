#include "reduced_filter.h"
#include <iostream>
#include <memory>
using namespace origami::embedded;
void require(bool b, const char *s)
{
    if (!b)
        throw std::runtime_error(s);
}
template <class T, int Count = 6> Parameters<T, Count> config()
{
    Parameters<T, Count> p;
    p.root.p = V3<T>(T(.2), T(-.11), T(.02));
    for (int i = 0; i < Count - 1; ++i)
    {
        p.joints[i].parent_point = V3<T>(T(.0501), 0, 0);
        p.joints[i].axis = V3<T>(0, 0, i % 2 ? T(-1) : T(1));
    }
    return p;
}
template <class T, int N, bool H> void run()
{
    using F = ReducedFilter<T, N, H>;
    auto f = std::make_unique<F>();
    auto repeat = std::make_unique<F>();
    auto p = config<T, N>();
    require(f->initialize(p), "valid initializer");
    require(repeat->initialize(p), "repeat initializer");
    std::array<Imu<T>, N> m;
    for (auto &x : m)
        x.force = V3<T>(0, 0, p.gravity);
    auto before = f->output(m);
    for (int i = 0; i < N; ++i)
        require((before[i].p - V3<T>(T(.2) + T(.0501) * i, T(-.11), T(.02))).norm() < T(1e-6),
                "initial FK");
    Eigen::internal::set_is_malloc_allowed(false);
    for (int k = 1; k <= 100; ++k)
    {
        require(f->step(m, T(k) * p.dt, k % 10 == 0), "stationary step");
        require(repeat->step(m, T(k) * p.dt, k % 10 == 0), "repeat stationary step");
    }
    require((f->numeric.L - repeat->numeric.L).cwiseAbs().maxCoeff() == T(0),
            "deterministic covariance factor");
    require((f->output(m)[0].p - repeat->output(m)[0].p).norm() == T(0), "deterministic state");
    auto out = f->output(m);
    const auto &P = f->numeric.physical_covariance();
    require(P.allFinite(), "finite covariance");
    require((P - P.transpose()).cwiseAbs().maxCoeff() < T(1e-5), "symmetry");
    for (int i = 0; i < N; ++i)
        require((out[i].p - before[i].p).norm() < T(1e-5), "stationary drift");
    auto projected = f->output_with_covariance(m);
    for (int i = 0; i < N; ++i)
        require(projected.position_cov[i].allFinite() && projected.velocity_cov[i].allFinite(),
                "FK covariance export");
    auto old = out[0].p;
    auto invalid = p;
    invalid.position_sigma = T(0);
    require(!f->initialize(invalid), "reject nonpositive observation standard deviation");
    require(!f->step(m, T(.1), false), "reject repeated timestamp");
    require(!f->step(m, T(.099), false), "reject backwards timestamp");
    require(!f->step(m, T(.102), false), "reject dropped sample interval");
    require(!f->step(m, std::numeric_limits<double>::infinity(), false),
            "reject infinite timestamp");
    m[0].gyro.x() = std::numeric_limits<T>::quiet_NaN();
    require(!f->step(m, T(.101), false), "reject invalid gyro");
    require((f->output(m)[0].p - old).norm() == T(0), "rejection mutated position");
    Eigen::internal::set_is_malloc_allowed(true);
    std::cout << "dimension=" << F::Dimension << " scalar=" << sizeof(T)
              << " object_bytes=" << sizeof(F) << '\n';
}
int main()
{
    try
    {
        static_assert(ReducedFilter<double, 6, true>::Dimension == 69);
        static_assert(ReducedFilter<double, 6, false>::Dimension == 55);
        static_assert(ReducedFilter<double, 2, true>::Dimension == 30);
        static_assert(ReducedFilter<double, 2, false>::Dimension == 23);
        run<double, 6, true>();
        run<double, 6, false>();
        run<double, 2, true>();
        run<double, 2, false>();
        run<float, 6, true>();
        run<float, 6, false>();
        run<float, 2, true>();
        run<float, 2, false>();
        // FK velocity agrees with a centered finite difference on a moving hinge.
        auto p = config<double>();
        Nav<double> a = p.root;
        a.v = V3<double>(.1, -.2, .3);
        V3<double> w(.2, -.1, .4);
        double theta = .7, nu = .9, h = 1e-5;
        auto b = forward<double>(a, p.joints[0], theta, nu, w);
        auto plus = a, minus = a;
        plus.p += a.v * h;
        minus.p -= a.v * h;
        plus.q = a.q * exp<double>(w * h);
        minus.q = a.q * exp<double>(-w * h);
        auto bp = forward<double>(plus, p.joints[0], theta + nu * h, nu, w),
             bm = forward<double>(minus, p.joints[0], theta - nu * h, nu, w);
        require(((bp.p - bm.p) / (2 * h) - b.v).norm() < 1e-9, "FK velocity finite difference");
        auto recovered =
            backward<double>(b, p.joints[0], theta, nu,
                             V3<double>(relative<double>(p.joints[0], theta).conjugate() * w +
                                        p.joints[0].axis * nu));
        require((recovered.p - a.p).norm() < 1e-12 && (recovered.v - a.v).norm() < 1e-12,
                "inverse FK");
        return 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
