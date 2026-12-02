#pragma once
// Shared by grouped experiments and the selected A-common/C-relative baseline.
namespace grouped
{
struct Frame
{
    double t;
    std::array<V3D, 4> gyro, force;
};
std::vector<Frame> read_raw_frames()
{
    std::ifstream input("data/v2/imu_datav2.csv");
    std::string line;
    std::getline(input, line);
    auto header = split(line);
    auto col = [&](const std::string& key)
    {
        auto it = std::find(header.begin(), header.end(), key);
        require(it != header.end(), "Missing IMU column");
        return std::distance(header.begin(), it);
    };
    int tc = col("time_s");
    std::array<std::array<int, 6>, 4> cols;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 6; ++j)
            cols[i][j] = col("imu" + std::to_string(i) + (j < 3 ? "_g" : "_a") +
                             std::string(1, "xyz"[j % 3]) + (j < 3 ? "_rad_s" : "_m_s2"));
    std::vector<Frame> frames;
    while (std::getline(input, line))
    {
        auto v = split(line);
        Frame f;
        f.t = std::stod(v[tc]);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 6; ++j)
                (j < 3 ? f.gyro[i][j] : f.force[i][j - 3]) = std::stod(v[cols[i][j]]);
        if (!frames.empty())
            require(f.t > frames.back().t, "Nonmonotonic IMU time");
        frames.push_back(f);
    }
    return frames;
}
struct Calibration
{
    size_t start;
    std::array<V3D, 4> position, bg, ba;
    std::array<Quaterniond, 4> q;
    double gyro_variance;
    Json description = Json::array();
};
Calibration calibrate(const Json& c, const Json& g, const std::vector<Frame>& frames)
{
    Calibration cal;
    cal.start = 0;
    double duration = c["single_cell"]["initial_alignment_duration_s"];
    while (cal.start < frames.size() && frames[cal.start].t - frames.front().t + 1e-9 < duration)
        ++cal.start;
    require(cal.start + 1 < frames.size(), "No navigation interval");
    double gravity = c["gravity_m_s2"];
    for (int i = 0; i < 4; ++i)
    {
        V3D force = V3D::Zero(), gyro = V3D::Zero();
        for (size_t k = 0; k <= cal.start; ++k)
        {
            require(frames[k].gyro[i].norm() < .05 &&
                        std::abs(frames[k].force[i].norm() - gravity) < .3,
                    "Initial calibration not stationary");
            force += frames[k].force[i];
            gyro += frames[k].gyro[i];
        }
        force /= double(cal.start + 1);
        gyro /= double(cal.start + 1);
        V3D up = force.normalized();
        cal.bg[i] = gyro;
        cal.ba[i] = (force.norm() - gravity) * up;
        Quaterniond q = Quaterniond::FromTwoVectors(up, V3D::UnitZ());
        auto R = q.toRotationMatrix();
        double yaw = std::atan2(R(1, 0), R(0, 0));
        cal.q[i] = (Quaterniond(Eigen::AngleAxisd(-yaw, V3D::UnitZ())) * q).normalized();
        cal.position[i] = vector3(g["provider_initial_positions_W_m"][i]);
        q = cal.q[i];
        cal.description.push_back({{"position_W_m", array(cal.position[i])},
                                   {"quaternion_WI_wxyz", {q.w(), q.x(), q.y(), q.z()}},
                                   {"gyro_bias_estimate_rad_s", array(cal.bg[i])},
                                   {"accel_parallel_bias_estimate_m_s2", array(cal.ba[i])}});
    }
    auto density = c["robot"]["eskf"]["noise_density"];
    double dt = (frames[cal.start].t - frames.front().t) / double(cal.start);
    cal.gyro_variance =
        mean_bias_error_variance(density["gyro_rad_s_sqrt_hz"].get<double>() / std::sqrt(dt),
                                 density["gyro_bias_random_walk"].get<double>(), cal.start + 1, dt);
    return cal;
}
void initialize(ErrorStateKalmanFilter& state, const Calibration& cal, int i)
{
    state.p = cal.position[i];
    state.v.setZero();
    state.attitude.q = cal.q[i];
    state.bg = cal.bg[i];
    state.ba = cal.ba[i];
}
void initialize(SingleCellEskf& filter, const Calibration& cal)
{
    for (int i = 0; i < 4; ++i)
        initialize(filter.nodes[i], cal, i);
    filter.initialize_gyro_bias_variance(cal.gyro_variance);
}
} // namespace grouped
