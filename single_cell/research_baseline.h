#pragma once
#include "v2_navigation.h"
namespace grouped
{
// Selected research pipeline: A common navigation and C relative p/v update.
// The historical D, full-state N3 and motion-aiding experiments are not executed.
void run_research_baseline(const std::filesystem::path& out)
{
    auto c = read_json("config/single_cell.json"),
         g = read_json("config/single_cell_geometry.json");
    auto frames = read_raw_frames();
    auto calibration = calibrate(c, g, frames);
    SingleCellEskf relative(c, g);
    initialize(relative, calibration);
    std::vector<ErrorStateKalmanFilter> independent;
    independent.reserve(4);
    for (int i = 0; i < 4; ++i)
    {
        independent.emplace_back(c, false, true, false, true);
        initialize(independent.back(), calibration, i);
    }
    Point common = mean(independent);
    MatrixX no_gauge = MatrixX::Zero(60, 1);
    std::filesystem::create_directories(out);
    std::ofstream states(out / "imu_states.csv"), common_file(out / "common_navigation.csv"),
        pivots(out / "pivot_constraints.csv"), updates(out / "constraint_updates.csv"),
        covariance(out / "covariance_diagnostics.csv");
    states << std::setprecision(17)
           << "time_s,mode,imu,px,py,pz,vx,vy,vz,qw,qx,qy,qz,bgx,bgy,bgz,bax,bay,baz\n";
    common_file << std::setprecision(17) << "time_s,mode,px,py,pz,vx,vy,vz\n";
    pivots << std::setprecision(17)
           << "time_s,mode,left_x,left_y,left_z,right_x,right_y,right_z,distance_m,nis,accepted,"
              "cross_lr_norm,min_eigenvalue,symmetry_error,min_correlation_eigenvalue\n";
    updates
        << std::setprecision(17)
        << "time_s,mode,accepted,nis,pre_residual_m,post_residual_m,common_position_change_m,"
           "common_velocity_change_m_s,attitude_change_rad,gyro_bias_change,accel_bias_change\n";
    covariance << std::setprecision(17)
               << "time_s,common_position_covariance_trace_m2,common_velocity_covariance_trace_m2_"
                  "s2,mean_relative_position_covariance_trace_m2,min_covariance_eigenvalue,min_"
                  "correlation_eigenvalue,symmetry_error\n";
    double max_common_p = 0, max_common_v = 0, max_step_p = 0, max_step_v = 0, max_step_q = 0,
           max_step_bg = 0, max_step_ba = 0, max_raw_q = 0, min_eigenvalue = INFINITY;
    size_t accepted = 0, rejected = 0;
    DiagnosticUpdate last;
    double next_update = frames[calibration.start].t, next_output = next_update;
    for (size_t k = calibration.start; k < frames.size(); ++k)
    {
        double time = frames[k].t;
        if (k > calibration.start)
        {
            double dt = time - frames[k - 1].t;
            std::array<V3D, 4> w, f;
            V3D acceleration = V3D::Zero();
            for (int i = 0; i < 4; ++i)
            {
                w[i] = .5 * (frames[k - 1].gyro[i] + frames[k].gyro[i]);
                f[i] = .5 * (frames[k - 1].force[i] + frames[k].force[i]);
                independent[i].propagate(w[i], f[i], dt);
                acceleration += .25 * independent[i].acceleration;
            }
            common.propagate(acceleration, dt);
            relative.propagate(w, f, dt);
        }
        if (time + 1e-9 >= next_update)
        {
            auto before = relative;
            Point prior = mean(before.nodes);
            last = ::update(relative, true, "relative_pv_n3", no_gauge);
            accepted += last.accepted;
            rejected += !last.accepted;
            Point after = mean(relative.nodes);
            double dp = (after.p - prior.p).norm(), dv = (after.v - prior.v).norm(), dq = 0,
                   dbg = 0, dba = 0;
            for (int i = 0; i < 4; ++i)
            {
                dq = std::max(
                    dq, before.nodes[i].attitude.q.angularDistance(relative.nodes[i].attitude.q));
                dbg = std::max(dbg, (before.nodes[i].bg - relative.nodes[i].bg).norm());
                dba = std::max(dba, (before.nodes[i].ba - relative.nodes[i].ba).norm());
            }
            max_step_p = std::max(max_step_p, dp);
            max_step_v = std::max(max_step_v, dv);
            max_step_q = std::max(max_step_q, dq);
            max_step_bg = std::max(max_step_bg, dbg);
            max_step_ba = std::max(max_step_ba, dba);
            updates << time << ",C," << last.accepted << ',' << last.nis << ',' << last.pre << ','
                    << last.post << ',' << dp << ',' << dv << ',' << dq << ',' << dbg << ',' << dba
                    << '\n';
            next_update += 1. / c["single_cell"]["update_rate_hz"].get<double>();
        }
        Point relative_mean = mean(relative.nodes);
        max_common_p = std::max(max_common_p, (common.p - relative_mean.p).norm());
        max_common_v = std::max(max_common_v, (common.v - relative_mean.v).norm());
        for (int i = 0; i < 4; ++i)
            max_raw_q = std::max(
                max_raw_q, independent[i].attitude.q.angularDistance(relative.nodes[i].attitude.q));
        if (time + 1e-9 >= next_output || k + 1 == frames.size())
        {
            common_file << time << ",C";
            for (auto value : {common.p, common.v})
                for (int j = 0; j < 3; ++j)
                    common_file << ',' << value[j];
            common_file << '\n';
            for (int i = 0; i < 4; ++i)
            {
                auto& n = relative.nodes[i];
                states << time << ",C," << i;
                for (auto value : {n.p, n.v})
                    for (int j = 0; j < 3; ++j)
                        states << ',' << value[j];
                auto q = n.attitude.q;
                states << ',' << q.w() << ',' << q.x() << ',' << q.y() << ',' << q.z();
                for (auto value : {n.bg, n.ba})
                    for (int j = 0; j < 3; ++j)
                        states << ',' << value[j];
                states << '\n';
            }
            Eigen::SelfAdjointEigenSolver<MatrixX> eigen(relative.P, Eigen::EigenvaluesOnly);
            double minimum = eigen.eigenvalues().minCoeff();
            min_eigenvalue = std::min(min_eigenvalue, minimum);
            VectorX sigma = relative.P.diagonal().cwiseSqrt();
            MatrixX correlation =
                sigma.cwiseInverse().asDiagonal() * relative.P * sigma.cwiseInverse().asDiagonal();
            Eigen::SelfAdjointEigenSolver<MatrixX> eig_correlation(correlation,
                                                                   Eigen::EigenvaluesOnly);
            double symmetry = (relative.P - relative.P.transpose()).norm(),
                   corr_min = eig_correlation.eigenvalues().minCoeff();
            auto h = relative.constraint(true).first;
            pivots << time << ",C";
            for (int j = 0; j < 7; ++j)
                pivots << ',' << h[j];
            pivots << ',' << last.nis << ',' << last.accepted << ','
                   << relative.P.topRightCorner(30, 30).norm() << ',' << minimum << ',' << symmetry
                   << ',' << corr_min << '\n';
            M3D common_p = M3D::Zero(), common_v = M3D::Zero();
            double individual_p_trace = 0;
            for (int i = 0; i < 4; ++i)
            {
                individual_p_trace += relative.P.block<3, 3>(15 * i, 15 * i).trace() * .25;
                for (int j = 0; j < 4; ++j)
                {
                    common_p += relative.P.block<3, 3>(15 * i, 15 * j) / 16.;
                    common_v += relative.P.block<3, 3>(15 * i + 3, 15 * j + 3) / 16.;
                }
            }
            covariance << time << ',' << common_p.trace() << ',' << common_v.trace() << ','
                       << individual_p_trace - common_p.trace() << ',' << minimum << ',' << corr_min
                       << ',' << symmetry << '\n';
            next_output += 1. / c["single_cell"]["output_rate_hz"].get<double>();
        }
    }
    require(max_common_p < 1e-8 && max_common_v < 1e-8, "Research common navigation parity failed");
    require(max_step_p < 1e-10 && max_step_v < 1e-10 && max_step_q < 1e-12 && max_step_bg == 0 &&
                max_step_ba == 0,
            "Research relative update changed frozen states");
    require(min_eigenvalue > -1e-10, "Research covariance lost numerical PSD");
    Json manifest = {
        {"name", "A_common_C_relative"},
        {"mode", "C"},
        {"status", "research_relative_constraint_filter"},
        {"statistical_consistency", "not_established"},
        {"common_navigation", "four independently rotated world accelerations, fixed equal "
                              "weights, explicit A integration"},
        {"relative_motion", "existing relative_pv_n3; mean p/v correction removed, attitude and "
                            "both biases unchanged"},
        {"P1", "existing kinematics.recover; relative geometry attached to A centroid by exporter"},
        {"input", "data/v2/imu_datav2.csv"},
        {"noise_mode", "raw"},
        {"navigation_start_s", frames[calibration.start].t},
        {"navigation_end_s", frames.back().t},
        {"stationary_samples", calibration.start + 1},
        {"initial_imu_states", calibration.description},
        {"gyro_bias_variance", calibration.gyro_variance},
        {"N3_length_m", relative.length},
        {"accepted", accepted},
        {"rejected", rejected},
        {"max_common_A_vs_C_position_m", max_common_p},
        {"max_common_A_vs_C_velocity_m_s", max_common_v},
        {"max_common_update_position_m", max_step_p},
        {"max_common_update_velocity_m_s", max_step_v},
        {"max_update_attitude_rad", max_step_q},
        {"max_update_gyro_bias", max_step_bg},
        {"max_update_accel_bias", max_step_ba},
        {"max_attitude_difference_from_independent_INS_rad", max_raw_q},
        {"sampled_min_covariance_eigenvalue", min_eigenvalue},
        {"disabled",
         {"standard_N3_full_feedback", "D_local_X_averaging", "ZUPT", "NHC", "gait_velocity",
          "external_position", "ToF", "recorded_pose_feedback"}},
        {"validated_scope",
         {"numerical state/noise Jacobians", "Joseph/cross-covariance/reset",
          "common p/v invariance", "matched full-record A/C propagation"}},
        {"pending_validation",
         {"long-term statistical covariance consistency",
          "systematic relative bias under broader folding configurations",
          "independent sensor/measurement-physics validation"}}};
    std::ofstream(out / "baseline_manifest.json") << manifest.dump(2) << '\n';
    std::cout << "Research baseline C completed; A common position parity " << max_common_p
              << " m\n";
}
} // namespace grouped
