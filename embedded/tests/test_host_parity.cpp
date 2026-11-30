#include "host_adapter.h"
#include "multi_imu_eskf.h"
#include <fstream>
#include <iostream>
#include <memory>
namespace e = origami::embedded;
using namespace origami;
void check(bool b, const char *s)
{
    if (!b)
        throw std::runtime_error(s);
}
int main(int argc, char **argv)
{
    try
    {
        if (argc != 2)
            return 2;
        std::string root = argv[1];
        Json c;
        std::ifstream(root + "/config/multi_imu_eskf.json") >> c;
        auto model = load_robot_model(root + "/robot/zbot_crack_L2.xml", c["robot"]["geometry"]);
        Calibration cal;
        cal.gyro.fill(V3D::Zero());
        cal.accel.fill(V3D::Zero());
        auto p = e::host_parameters<double>(c, model, cal);
        // T03/T10: identical nominal mechanics, transition and process-noise mapping.
        ErrorStateKalmanFilter old(c, true, false, false, true);
        e::Nav<double> nav = p.root;
        old.p = nav.p;
        old.v = nav.v;
        old.attitude.q = nav.q;
        Eigen::Matrix<double, 15, 15> phi;
        Eigen::Matrix<double, 15, 12> G;
        for (int k = 0; k < 100; ++k)
        {
            e::Imu<double> m;
            m.gyro = e::V3<double>(.2, -.1, .3);
            m.force = e::V3<double>(1, .3, 9.81);
            old.propagate(m.gyro, m.force, .001);
            e::mechanize<double>(nav, m, .001, 9.81, phi, G);
            check((nav.p - old.p).norm() < 1e-12 && (nav.v - old.v).norm() < 1e-12 &&
                      nav.q.angularDistance(old.attitude.q) < 1e-12,
                  "D3b nominal parity");
            check((phi - old.transition).norm() < 1e-11 && (G - old.noise_mapping).norm() < 1e-11,
                  "D3b error propagation parity");
        }
        using H = e::ReducedFilter<double, 6, true>;
        using M = e::ReducedFilter<double, 6, false>;
        static_assert(M::theta_offset() == 9 && M::error_index(0, 9) == 19 &&
                      M::error_index(0, 12) == 37);
        auto h = std::make_unique<H>();
        auto minimal = std::make_unique<M>();
        h->initialize(p);
        minimal->initialize(p);
        std::array<e::Imu<double>, 6> input;
        for (auto &i : input)
            i.force = e::V3<double>(0, 0, 9.81);
        // The new fixed-memory 90-state reference preserves the original D3b.
        c["joint_filter"]["enable_joint_axis_constraint"] = true;
        MultiImuEskf reference(c, model);
        auto fixed90 = std::make_unique<e::ReducedFilter<double, 6, true, 6>>();
        check(fixed90->initialize(p), "90-state initialization");
        ImuMeasurements sample;
        std::array<e::Imu<double>, 6> raw;
        for (int i = 0; i < 6; ++i)
        {
            sample.gyro[i] = V3D(.2, -.1, .3);
            sample.force[i] = V3D(1, .3, 9.81);
            raw[i].gyro = sample.gyro[i];
            raw[i].force = sample.force[i];
        }
        for (int k = 1; k <= 100; ++k)
        {
            reference.propagate(sample, .001);
            if (k % 10 == 0)
                reference.update(k * .001);
            check(fixed90->step(raw, k * .001, k % 10 == 0), "fixed 90 propagation");
        }
        auto fixed_output = fixed90->output(raw);
        for (int i = 0; i < 6; ++i)
            check((fixed_output[i].p - reference.nodes[i].p).norm() < 1e-9 &&
                      (fixed_output[i].v - reference.nodes[i].v).norm() < 1e-9 &&
                      fixed_output[i].q.angularDistance(reference.nodes[i].attitude.q) < 1e-9,
                  "90-state D3b state parity");
        check((fixed90->numeric.physical_covariance() - reference.P).norm() < 1e-9,
              "90-state D3b covariance parity");
        // T04/T05: finite differences at a legal nonzero folded geometry.
        std::array<double, 5> angles{{.3, 1.5, .9, 1.5707963267948966, .7}};
        auto fk = forward_shape(model, Quaterniond::Identity(), angles);
        for (int i = 0; i < 3; ++i)
        {
            h->full[i].p = p.root.p + fk.position[i + 1];
            h->full[i].q = fk.rotation[i + 1];
        }
        h->theta = {angles[0], angles[3], angles[4]};
        check(h->geometry_update(), "legal fold update");
        auto jac = h->last_geometry_jacobian();
        auto saved = h->full;
        auto residual = [&]()
        {
            Eigen::Matrix<double, 10, 1> r;
            int row = 0;
            for (int i = 0; i < 2; ++i)
            {
                auto &a = h->full[i];
                auto &b = h->full[i + 1];
                auto &j = p.joints[i + 1];
                auto A = a.q.toRotationMatrix(), B = b.q.toRotationMatrix();
                r.segment<3>(row) = a.p + A * j.parent_point - b.p - B * j.child_point;
                row += 3;
                e::V3<double> wa = A * (j.rest * j.axis), wb = B * j.axis,
                              seed = std::abs(wa.x()) < .8 ? e::V3<double>::UnitX()
                                                           : e::V3<double>::UnitY();
                Eigen::Matrix<double, 3, 2> t;
                t.col(0) = (seed - wa * wa.dot(seed)).normalized();
                t.col(1) = wa.cross(t.col(0));
                r.segment<2>(row) = t.transpose() * wa.cross(wb);
                row += 2;
            }
            return r;
        };
        for (int k = 0; k < 45; ++k)
        {
            auto perturb = [&](double d)
            {
                int node = k / 15, col = k % 15;
                if (col < 3)
                    h->full[node].p[col] += d;
                else if (col >= 6 && col < 9)
                {
                    e::V3<double> v = e::V3<double>::Zero();
                    v[col - 6] = d;
                    h->full[node].q = (h->full[node].q * e::exp<double>(v)).normalized();
                }
            };
            perturb(1e-6);
            auto plus = residual();
            h->full = saved;
            perturb(-1e-6);
            auto minus = residual();
            h->full = saved;
            check(((plus - minus) / 2e-6 - jac.col(k)).norm() < 1e-7,
                  "hinge finite difference Jacobian");
        }
        // T06/T08/T09: no truth is available to core; this fixture evaluates its FK.
        auto out = h->output(input);
        for (int i : {0, 4, 5})
            check((out[i].p - (p.root.p + fk.position[i])).norm() < 1e-11 &&
                      out[i].q.angularDistance(fk.rotation[i]) < 1e-11,
                  "hybrid FK parity");
        minimal->theta = angles;
        auto mo = minimal->output(input);
        for (int i = 0; i < 6; ++i)
            check((mo[i].p - (p.root.p + fk.position[i])).norm() < 1e-11, "minimal FK parity");
        check(minimal->numeric.updates == 0, "minimal FK must not re-add geometry");
        // T18/T19: root factor propagation equals physical covariance propagation.
        e::NumericBackend<double, 4, 4, 2> n;
        n.scale << .001, .05, .1, .01;
        Eigen::Matrix4d initial = Eigen::Matrix4d::Identity();
        n.initialize(initial);
        Eigen::Matrix4d F = Eigen::Matrix4d::Identity(), W = initial * .01;
        F(0, 1) = .001;
        check(n.propagate(F, W), "scaled propagation");
        check((n.physical_covariance() - (F * F.transpose() + W * W.transpose())).norm() < 1e-10,
              "scale/unscale covariance");
        std::cout << "D3b mechanics, H69 hinge Jacobians, H69/M55 FK, scaling passed\n";
        return 0;
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
