#include "host_adapter.h"
#include "memory_probe.h"
#include <chrono>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
using namespace origami;
namespace e = origami::embedded;
#ifndef ESTIMATOR_COUNT
#define ESTIMATOR_COUNT 6
#endif
#ifndef ESTIMATOR_HYBRID
#define ESTIMATOR_HYBRID 1
#endif
#ifndef ESTIMATOR_NAVIGATION
#define ESTIMATOR_NAVIGATION 0
#endif
#ifndef ESTIMATOR_FLOAT
#define ESTIMATOR_FLOAT 0
#endif
using Real = std::conditional_t<ESTIMATOR_FLOAT, float, double>;
using Filter =
    e::ReducedFilter<Real, ESTIMATOR_COUNT, bool(ESTIMATOR_HYBRID), ESTIMATOR_NAVIGATION>;
static thread_local bool measuring_allocations = false;
static thread_local size_t allocation_calls = 0;
extern "C" void *__real_malloc(size_t);
extern "C" void *__wrap_malloc(size_t n)
{
    if (measuring_allocations)
        ++allocation_calls;
    return __real_malloc(n);
}
int main(int argc, char **argv)
{
    try
    {
        if (argc != 4)
            throw std::runtime_error("benchmark_reduced ROOT DATA OUTPUT");
        std::string root = argv[1], folder = argv[3];
        std::filesystem::create_directories(folder);
        Json c;
        std::ifstream(root + "/config/multi_imu_eskf.json") >> c;
        auto model = load_robot_model(root + "/robot/zbot_crack_L2.xml", c["robot"]["geometry"]);
        auto data = read_simulation(argv[2], 1000);
        const std::string name = ESTIMATOR_NAVIGATION == 6 ? "D3b-90"
                                 : ESTIMATOR_HYBRID
                                     ? (ESTIMATOR_COUNT == 6 ? "H69-GEO" : "PAIR30-GEO")
                                     : (ESTIMATOR_COUNT == 6 ? "M55-FK" : "PAIR23-FK");
        std::ofstream metrics(folder + "/" + name + "_" + std::to_string(sizeof(Real) * 8) +
                              ".csv");
        metrics << "seed,imu_count,dimension,ate_m,rpe_1s_m,relative_position_rmse_m,attitude_rmse_"
                   "rad,joint_rmse_rad,final_error_m,mean_us,worst_us,object_bytes,covariance_"
                   "bytes,observed_stack_bytes,observed_working_bytes,malloc_calls_in_step,"
                   "factor_min_eigenvalue,reconstructed_min_eigenvalue,symmetry_error,nonfinite_"
                   "states,numeric_failures,passed\n";
        metrics << std::setprecision(17);
        int seeds = std::getenv("ESTIMATOR_SEEDS") ? std::stoi(std::getenv("ESTIMATOR_SEEDS")) : 30;
        int failures = 0;
        for (int seed = 42; seed < 42 + seeds; ++seed)
        {
            c["noise"]["seed"] = seed;
            auto seq = make_calibration_sequence(c, "full", data, 5000);
            ShapeState shape;
            std::array<double, 5> a{};
            shape = forward_shape(model, Quaterniond::Identity(), a);
            std::vector<ImuMeasurements> window(seq.stationary.end() - 2000, seq.stationary.end());
            auto cal = estimate_stationary_bias(window, shape, c, .001);
            if (!cal.available)
                throw std::runtime_error("Calibration rejected");
            auto f = std::make_unique<Filter>();
            if (!f->initialize(e::host_parameters<Real, ESTIMATOR_COUNT>(c, model, cal)))
                throw std::runtime_error("Invalid initializer");
            double sum = 0, rpe = 0, rel = 0, att = 0, joint_error = 0, last = 0, total = 0,
                   worst = 0;
            size_t pairs = 0, k = 0;
            std::deque<std::pair<Eigen::Vector3d, Eigen::Vector3d>> history;
            size_t nonfinite = 0;
            bool passed = true;
            std::ofstream trajectory;
            if (seed == 42)
            {
                trajectory.open(folder + "/" + name + "_" + std::to_string(sizeof(Real) * 8) +
                                "_trajectory.csv");
                trajectory << "time,x,y,z,truth_x,truth_y,truth_z,error_m\n";
                trajectory << std::setprecision(17);
            }
            for (; k < data.size(); ++k)
            {
                std::array<e::Imu<Real>, ESTIMATOR_COUNT> input;
                for (int i = 0; i < ESTIMATOR_COUNT; ++i)
                {
                    input[i].gyro = seq.dynamic[k].measured.gyro[i].cast<Real>();
                    input[i].force = seq.dynamic[k].measured.force[i].cast<Real>();
                }
                auto tic = std::chrono::steady_clock::now();
                Eigen::internal::set_is_malloc_allowed(false);
                bool ok = f->step(input, (k + 1) * .001, (k + 1) % 10 == 0);
                auto out = f->output(input);
                Eigen::internal::set_is_malloc_allowed(true);
                double us = std::chrono::duration<double, std::micro>(
                                std::chrono::steady_clock::now() - tic)
                                .count();
                for (const auto &node : out)
                    if (!node.p.allFinite() || !node.v.allFinite() ||
                        !node.q.coeffs().allFinite() || !node.bg.allFinite() ||
                        !node.ba.allFinite())
                        ++nonfinite;
                ok = ok && nonfinite == 0;
                if (!ok)
                {
                    passed = false;
                    break;
                }
                total += us;
                worst = std::max(worst, us);
                Eigen::Vector3d p = out[0].p.template cast<double>(),
                                truth = data[k].truth.markers[0];
                last = (p - truth).norm();
                sum += last * last;
                rel += ((out[ESTIMATOR_COUNT - 1].p - out[0].p).template cast<double>() -
                        (data[k].truth.markers[ESTIMATOR_COUNT - 1] - truth))
                           .squaredNorm();
                double angle =
                    out[0].q.template cast<double>().angularDistance(data[k].truth.orientation[0]);
                att += angle * angle;
                for (int j = 0; j < ESTIMATOR_COUNT - 1; ++j)
                {
                    double estimated = joint_angle_from_relative(
                        model.joints[j],
                        (out[j].q.conjugate() * out[j + 1].q).template cast<double>(), 0);
                    double actual = joint_angle_from_relative(
                        model.joints[j],
                        data[k].truth.orientation[j].conjugate() * data[k].truth.orientation[j + 1],
                        0);
                    double err =
                        std::atan2(std::sin(estimated - actual), std::cos(estimated - actual));
                    joint_error += err * err;
                }
                history.push_back({p, truth});
                if (history.size() > 1000)
                {
                    rpe += ((p - history.front().first) - (truth - history.front().second))
                               .squaredNorm();
                    history.pop_front();
                    ++pairs;
                }
                if (seed == 42 && k % 10 == 0)
                    trajectory << (k + 1) * .001 << ',' << p.x() << ',' << p.y() << ',' << p.z()
                               << ',' << truth.x() << ',' << truth.y() << ',' << truth.z() << ','
                               << last << '\n';
            }
            double factor_min = NAN, reconstructed_min = NAN, symmetry = NAN;
            if (passed)
            {
                Eigen::MatrixXd A = f->numeric.physical_factor().template cast<double>();
                Eigen::MatrixXd certificate = A * A.transpose();
                Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> cert(certificate);
                factor_min = cert.eigenvalues().minCoeff();
                Eigen::MatrixXd exported = f->numeric.physical_covariance().template cast<double>();
                Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> check(exported);
                reconstructed_min = check.eigenvalues().minCoeff();
                symmetry = (exported - exported.transpose()).cwiseAbs().maxCoeff();
                passed = cert.info() == Eigen::Success && exported.allFinite() &&
                         factor_min >= -64 * Filter::Dimension *
                                           std::numeric_limits<double>::epsilon() *
                                           certificate.norm();
            }
            size_t stack_bytes = 0, calls = 0;
            if (seed == 42 && passed)
            {
                if (!f->initialize(f->params))
                    throw std::runtime_error("Memory probe reset failed");
                auto exercise = [&]()
                {
                    Eigen::internal::set_is_malloc_allowed(false);
                    measuring_allocations = true;
                    allocation_calls = 0;
                    bool ok = true;
                    for (size_t j = 0; j < data.size(); ++j)
                    {
                        std::array<e::Imu<Real>, ESTIMATOR_COUNT> sample;
                        for (int i = 0; i < ESTIMATOR_COUNT; ++i)
                        {
                            sample[i].gyro = seq.dynamic[j].measured.gyro[i].cast<Real>();
                            sample[i].force = seq.dynamic[j].measured.force[i].cast<Real>();
                        }
                        if (!f->step(sample, (j + 1) * .001, (j + 1) % 10 == 0))
                        {
                            ok = false;
                            break;
                        }
                        auto output = f->output(sample);
                        if (!output[0].p.allFinite())
                        {
                            ok = false;
                            break;
                        }
                    }
                    calls = allocation_calls;
                    measuring_allocations = false;
                    Eigen::internal::set_is_malloc_allowed(true);
                    return ok;
                };
                auto memory = e::probe_stack(exercise);
                stack_bytes = memory.stack_bytes;
                passed = passed && memory.passed && calls == 0;
            }
            if (!passed)
                ++failures;
            metrics << seed << ',' << ESTIMATOR_COUNT << ',' << Filter::Dimension << ','
                    << (passed ? std::sqrt(sum / k) : NAN) << ','
                    << (passed ? std::sqrt(rpe / pairs) : NAN) << ','
                    << (passed ? std::sqrt(rel / k) : NAN) << ','
                    << (passed ? std::sqrt(att / k) : NAN) << ','
                    << (passed ? std::sqrt(joint_error / (k * (ESTIMATOR_COUNT - 1))) : NAN) << ','
                    << (passed ? last : NAN) << ',' << total / std::max(size_t(1), k) << ','
                    << worst << ',' << sizeof(Filter) << ','
                    << Filter::Dimension * Filter::Dimension * sizeof(Real) << ',' << stack_bytes
                    << ',' << (stack_bytes ? sizeof(Filter) + stack_bytes : 0) << ',' << calls
                    << ',' << factor_min << ',' << reconstructed_min << ',' << symmetry << ','
                    << nonfinite << ',' << f->numeric.failures << ',' << passed << '\n';
            metrics.flush();
            std::cerr << name << ' ' << sizeof(Real) * 8 << " seed=" << seed << " passed=" << passed
                      << '\n';
        }
        return failures ? 1 : 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
