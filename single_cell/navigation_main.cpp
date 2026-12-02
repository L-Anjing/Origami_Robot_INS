// Isolated joint-navigation diagnostics. Original CSV and production update stay unchanged.
#include "single_cell_eskf.h"
#include "static_calibration.h"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace origami;
Json read_json(const std::string& path)
{
    std::ifstream f(path);
    Json j;
    f >> j;
    return j;
}
std::vector<std::string> split(const std::string& line)
{
    std::stringstream s(line);
    std::string v;
    std::vector<std::string> out;
    while (std::getline(s, v, ','))
    {
        if (!v.empty() && v.back() == '\r')
            v.pop_back();
        out.push_back(v);
    }
    return out;
}
MatrixX qr_factor(const MatrixX& columns)
{
    Eigen::HouseholderQR<MatrixX> qr(columns.transpose());
    MatrixX upper =
        qr.matrixQR().topLeftCorner(columns.rows(), columns.rows()).triangularView<Eigen::Upper>();
    return upper.transpose();
}
VectorX scales()
{
    VectorX d(60);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 15; ++j)
            d[15 * i + j] = j < 3 ? .05 : j < 6 ? .05 : j < 9 ? .1 : j < 12 ? .001 : .1;
    return d;
}
MatrixX gauge(const SingleCellEskf& f)
{
    MatrixX N = MatrixX::Zero(60, 7);
    for (int i = 0; i < 4; ++i)
    {
        N.block<3, 3>(15 * i, 0).setIdentity();
        N.block<3, 3>(15 * i + 3, 3).setIdentity();
        N.block<3, 1>(15 * i, 6) = V3D::UnitZ().cross(f.nodes[i].p);
        N.block<3, 1>(15 * i + 3, 6) = V3D::UnitZ().cross(f.nodes[i].v);
        N.block<3, 1>(15 * i + 6, 6) = f.nodes[i].attitude.q.conjugate() * V3D::UnitZ();
    }
    return N;
}
MatrixX project_jacobian(const MatrixX& H, const MatrixX& N)
{
    VectorX d = scales();
    MatrixX scaled = N;
    for (int row = 0; row < 60; ++row)
        scaled.row(row) /= d[row];
    Eigen::ColPivHouseholderQR<MatrixX> qr(scaled);
    qr.setThreshold(1e-12);
    MatrixX Q = qr.householderQ() * MatrixX::Identity(60, qr.rank());
    MatrixX A = H * d.asDiagonal();
    A -= (A * Q) * Q.transpose();
    return A * d.cwiseInverse().asDiagonal();
}
void project_common_pv(MatrixX& K, bool separate_components = false)
{
    int size = separate_components ? 2 : 4;
    for (int first = 0; first < 4; first += size)
        for (int offset : {0, 3})
        {
            MatrixX mean = MatrixX::Zero(3, K.cols());
            for (int i = first; i < first + size; ++i)
                mean += K.middleRows(15 * i + offset, 3) / double(size);
            for (int i = first; i < first + size; ++i)
                K.middleRows(15 * i + offset, 3) -= mean;
        }
}
struct DiagnosticUpdate
{
    bool accepted = false;
    double nis = 0, pre = 0, post = 0, position_step = 0, attitude_step = 0, common_p_gain = 0,
           common_v_gain = 0, raw_HN = 0, used_HN = 0;
};
DiagnosticUpdate update(SingleCellEskf& f, bool distance, const std::string& policy, MatrixX& N)
{
    auto [h, H] = f.constraint(distance);
    DiagnosticUpdate z;
    z.pre = h.norm();
    z.raw_HN = (H * N).norm();
    if (policy.find("oc_") == 0)
        H = project_jacobian(H, N);
    z.used_HN = (H * N).norm();
    VectorX variance = VectorX::Constant(h.size(), f.sigma_position * f.sigma_position);
    if (distance)
        variance[6] = f.sigma_distance * f.sigma_distance;
    MatrixX U = H * f.factor, HP = U * f.factor.transpose(), S = U * U.transpose();
    S.diagonal() += variance;
    Eigen::LDLT<MatrixX> solver(S);
    z.nis = h.dot(solver.solve(h));
    if (!std::isfinite(z.nis) || z.nis > (distance ? f.gate3 : f.gate2))
    {
        z.post = z.pre;
        return z;
    }
    MatrixX K = solver.solve(HP).transpose();
    bool relative = policy == "relative_pv_n2" || policy == "relative_pv_n2_global_only" ||
                    policy == "relative_pv_n3" || policy == "oc_relative_pv_n3";
    if (relative)
        for (int i = 0; i < 4; ++i)
            K.middleRows(15 * i + 6, 9).setZero();
    if (relative || policy == "no_common_pv_n3")
        project_common_pv(K, policy == "relative_pv_n2");
    MatrixX kp = MatrixX::Zero(3, h.size()), kv = kp;
    for (int i = 0; i < 4; ++i)
    {
        kp += .25 * K.middleRows(15 * i, 3);
        kv += .25 * K.middleRows(15 * i + 3, 3);
    }
    z.common_p_gain = kp.norm();
    z.common_v_gain = kv.norm();
    VectorX dx = -K * h;
    MatrixX columns(60, 60 + h.size());
    columns.leftCols(60) = f.factor - K * U;
    columns.rightCols(h.size()) = K * variance.cwiseSqrt().asDiagonal();
    if (policy != "standard_n3")
    {
        f.factor = qr_factor(columns);
        f.P.noalias() = f.factor * f.factor.transpose();
    }
    for (int i = 0; i < 4; ++i)
    {
        N.middleRows(15 * i + 6, 3) =
            (right_jacobian(dx.segment<3>(15 * i + 6)) * N.middleRows(15 * i + 6, 3)).eval();
        z.position_step = std::max(z.position_step, dx.segment<3>(15 * i).norm());
        z.attitude_step = std::max(z.attitude_step, dx.segment<3>(15 * i + 6).norm() * 180 / pi);
    }
    if (policy == "standard_n3")
        f.update(distance);
    else
        f.inject(dx);
    z.post = f.constraint(distance).first.norm();
    z.accepted = true;
    if (!f.P.allFinite())
        throw std::runtime_error("Nonfinite diagnostic covariance");
    return z;
}
#include "research_baseline.h"
int main(int argc, char** argv)
{
    try
    {
        std::filesystem::path output = "results/single_cell_research_baseline";
        if (argc == 2) output = argv[1];
        else if (argc == 3 && std::string(argv[1]) == "--research-baseline") output = argv[2];
        else if (argc != 1) throw std::invalid_argument("Usage: single_cell_navigation [output_directory]");
        grouped::run_research_baseline(output);
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
