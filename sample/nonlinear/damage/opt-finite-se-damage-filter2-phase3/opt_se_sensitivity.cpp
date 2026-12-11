#include "opt_finite_strain.hpp"
#include <Eigen/LU>
#include <Eigen/SparseLU>
#include <algorithm>
#include <array>
#include <basis/bmatrix.hpp>
#include <basis/bmatrix_total.hpp>
#include <limits>
#include <stdexcept>

namespace icarat
{
namespace opt_finite_strain
{
using namespace Eigen;
using namespace std;
namespace
{
DamageLawValue compressionLaw(FiniteNeoHookedamage &element, double tau)
{
  const double trial = element.computeCompressionDamage(tau);
  if(trial <= 0.0 || trial >= 0.999)
    return {trial, 0.0};

  // Differentiate the forward trial law, including its sigmoid and clipping.
  // Sharing the forward evaluation keeps this valid if its coefficients change.
  const double h = cbrt(numeric_limits<double>::epsilon()) * max(1.0, tau);
  const double plus = element.computeCompressionDamage(tau + h);
  const double minus = element.computeCompressionDamage(tau - h);
  if(minus <= 0.0)
    return {trial, (plus - trial) / h};
  if(plus >= 0.999)
    return {trial, (trial - minus) / h};
  return {trial, (plus - minus) / (2.0 * h)};
}
VectorXd stressVoigt(const MatrixXd &S)
{
  VectorXd v(S.rows() == 2 ? 3 : 6);
  if(S.rows() == 2)
    v << S(0, 0), S(1, 1), S(0, 1);
  else
    v << S(0, 0), S(1, 1), S(2, 2), S(0, 1), S(1, 2), S(2, 0);
  return v;
}
VectorXd strainVoigt(const MatrixXd &E)
{
  VectorXd v = stressVoigt(E);
  v.tail(E.rows() == 2 ? 1 : 3) *= 2.0;
  return v;
}
struct Point
{
  VectorXd strain, stress0;
  MatrixXd strainU,
      stress0U; // derivatives w.r.t. effective displacement gamma*u
  double weight;
};
struct ElementState
{
  vector<Point> points;
  vector<int> dofs;
  VectorXd u;
  VectorXd force;
  // 平衡方程式の偏微分
  VectorXd dRdD;
  VectorXd dRdrho;

  MatrixXd Ke;
  double tau = 0.0;
  VectorXd dtaudu;
  double dtaudrho = 0.0;

  // 応力三軸度とその偏微分
  double triax = 0.0;
  VectorXd detadu;
  double detadrho = 0.0;

  // 材料補間に関する変数
  double ratio = 0.0;
  double gamma = 0.0;
};

ElementState evaluate(FEM &fem, FiniteNeoHookedamage &e,
                      const vector<Node> &node, const DamageFrame &frame,
                      int nel, double dgammadrho, bool derivatives)
{
  const int ndim = fem.ndim;

  if((ndim != 2 && ndim != 3) || fem.voigt != (ndim == 2 ? 3 : 6) ||
     e.numdof != ndim * e.ne || e.ipmax <= 0 || e.ipmax > 9)
    throw runtime_error(
        "Unsupported dimension, DOFs or quadrature in damage adjoint.");

  if(ndim == 2 && e.mattype() != "plane_strain")
    throw runtime_error("2D damage adjoint supports plane_strain only.");

  // 材料定数
  const double rho = e.design_s();
  const double young = SIMP(e.young1(), e.young2(), rho, e.pp());

  if(!(young > 0.0))
    throw runtime_error("Nonpositive interpolated Young's modulus.");

  ElementState result;

  result.ratio =
      e.pp() * pow(rho, e.pp() - 1.0) * (e.young2() - e.young1()) / young;

  result.gamma = e.gamma();

  result.u.resize(e.numdof);
  result.dofs.resize(e.numdof);

  result.dtaudu = VectorXd::Zero(e.numdof);
  result.detadu = VectorXd::Zero(e.numdof);

  const double mu = young / (2.0 * (1.0 + e.poisson()));

  const double kappa =
      young * e.poisson() / ((1.0 + e.poisson()) * (1.0 - 2.0 * e.poisson())) +
      2.0 * mu / 3.0;

  // 節点座標と補間後の変位
  MatrixXd X(e.ne, ndim);
  MatrixXd U(e.ne, ndim);

  for(int i = 0; i < e.ne; ++i)
  {
    for(int j = 0; j < ndim; ++j)
    {
      const int s = ndim * i + j;

      X(i, j) = node[e.nodeID[i]].x[j];

      result.u(s) = frame.displacement(e.nodeID[i], j);

      U(i, j) = result.gamma * result.u(s);

      result.dofs[s] = node[e.nodeID[i]].dof[j];
    }
  }

  const MatrixXd I = MatrixXd::Identity(ndim, ndim);

  // 非線形・線形剛性行列
  MatrixXd Ke_nonlinear = MatrixXd::Zero(e.numdof, e.numdof);
  MatrixXd Ke_linear = MatrixXd::Zero(e.numdof, e.numdof);

  // 損傷を考慮する前の非線形内力
  VectorXd force_nonlinear0 = VectorXd::Zero(e.numdof);

  BmatrixTotal total;
  Bmatrix linear;

  const double damage = frame.damage(nel);

  // ガウス積分
  for(int ip = 0; ip < e.ipmax; ++ip)
  {
    double jac = 0.0;

    MatrixXd N = MatrixXd::Zero(ndim, e.numdof);
    MatrixXd BL = MatrixXd::Zero(fem.voigt, e.numdof);
    MatrixXd BNL = MatrixXd::Zero(ndim * ndim, e.numdof);

    MatrixXd F(ndim, ndim);

    total.make(BL, BNL, N, jac, F, e.eType, e.ipmax, X, U, ip);

    const double J = F.determinant();

    if(!(jac > 0.0) || !(J > 0.0))
      throw runtime_error(
          "Invalid reference or deformation Jacobian in damage adjoint.");

    // 有限変形の運動学
    const MatrixXd C = F.transpose() * F;
    const MatrixXd Cinv = C.inverse();
    const MatrixXd Finv = F.inverse();

    const double Jm23 = pow(J, -2.0 / 3.0);
    const double trace3D = C.trace() + (ndim == 2 ? 1.0 : 0.0);

    // 損傷前の第2PK応力
    const MatrixXd S0 =
        mu * Jm23 * (I - trace3D / 3.0 * Cinv) + kappa * J * (J - 1.0) * Cinv;

    // ひずみエネルギー密度
    const double psi =
        0.5 * mu * (trace3D * Jm23 - 3.0) + 0.5 * kappa * (J - 1.0) * (J - 1.0);

    // エネルギーノルム
    const double tau = sqrt(2.0 * abs(psi));

    result.tau += tau / e.ipmax;

    // 右Cauchy-Green変形テンソルの偏差成分
    Matrix3d devC = Matrix3d::Identity();

    devC.topLeftCorner(ndim, ndim) = C;

    devC.diagonal().array() -= trace3D / 3.0;

    // von Mises相当応力
    const double misesC = sqrt(1.5 * devC.squaredNorm());

    const double stressScale = mu * Jm23 / J;

    const double mises = stressScale * misesC;

    // 応力三軸度
    constexpr double misesFloor = 1.e-12;

    const double denominator = max(mises, misesFloor);

    const double eta = kappa * (J - 1.0) / denominator;

    result.triax += eta / e.ipmax;

    // ガウス点情報
    Point p;

    p.strain = strainVoigt(0.5 * (C - I));
    p.stress0 = stressVoigt(S0);
    p.weight = jac;

    // 損傷前の非線形内力
    force_nonlinear0 += BL.transpose() * p.stress0 * jac;

    if(derivatives)
    {
      // 補間後の変位に対するひずみ・応力の微分
      p.strainU = BL;
      p.stress0U.resize(fem.voigt, e.numdof);

      // エネルギーノルムの変位微分
      if(tau > 0.0)
      {
        result.dtaudu += (psi > 0.0 ? 1.0 : -1.0) * result.gamma *
                         BL.transpose() * p.stress0 / (tau * e.ipmax);
      }

      // 各要素自由度に対する偏微分
      for(int s = 0; s < e.numdof; ++s)
      {
        // 変形勾配の微分
        MatrixXd dF = MatrixXd::Zero(ndim, ndim);

        for(int k = 0; k < ndim; ++k)
          dF(s % ndim, k) = BNL(ndim * k, ndim * (s / ndim));

        // 右Cauchy-Green変形テンソルの微分
        const MatrixXd dC = dF.transpose() * F + F.transpose() * dF;

        const MatrixXd dCinv = -Cinv * dC * Cinv;

        // 体積変化率の微分
        const double dJ = J * (Finv * dF).trace();

        // von Mises相当応力の微分
        double dMises = 0.0;

        if(mises > misesFloor)
        {
          dMises =
              stressScale *
              (1.5 * devC.topLeftCorner(ndim, ndim).cwiseProduct(dC).sum() /
                   misesC -
               (5.0 / 3.0) * misesC * dJ / J);
        }

        // 応力三軸度の微分
        const double dEta =
            (kappa * dJ - eta * dMises) / (denominator * e.ipmax);

        result.detadu(s) += result.gamma * dEta;

        result.detadrho += dgammadrho * result.u(s) * dEta;

        // 損傷前の第2PK応力の微分
        const MatrixXd dS0 =
            mu * Jm23 *
                (-2.0 / 3.0 * dJ / J * (I - trace3D / 3.0 * Cinv) -
                 dC.trace() / 3.0 * Cinv - trace3D / 3.0 * dCinv) +
            kappa * ((2.0 * J - 1.0) * dJ * Cinv + J * (J - 1.0) * dCinv);

        p.stress0U.col(s) = stressVoigt(dS0);

        // BLの変位微分
        MatrixXd dBL = MatrixXd::Zero(fem.voigt, e.numdof);

        const int vi2[3] = {0, 1, 0};
        const int vj2[3] = {0, 1, 1};

        const int vi3[6] = {0, 1, 2, 0, 1, 2};
        const int vj3[6] = {0, 1, 2, 1, 2, 0};

        const int *vi = ndim == 2 ? vi2 : vi3;
        const int *vj = ndim == 2 ? vj2 : vj3;

        for(int t = 0; t < e.numdof; ++t)
        {
          for(int v = 0; v < fem.voigt; ++v)
          {
            const int i = vi[v];
            const int j = vj[v];

            dBL(v, t) = dF(t % ndim, i) * BNL(ndim * j, ndim * (t / ndim));

            if(i != j)
            {
              dBL(v, t) += dF(t % ndim, j) * BNL(ndim * i, ndim * (t / ndim));
            }
          }
        }

        // 非線形接線剛性行列
        Ke_nonlinear.col(s) +=
            (1.0 - damage) *
            (dBL.transpose() * p.stress0 + BL.transpose() * p.stress0U.col(s)) *
            jac;
      }

      // 材料定数の変化によるtauの密度微分
      result.dtaudrho += result.ratio * tau / (2.0 * e.ipmax);

      // von Mises応力の下限値が有効な場合
      if(mises <= misesFloor)
      {
        result.detadrho += result.ratio * eta / e.ipmax;
      }

      // gammaの変化によるtauの密度微分
      if(tau > 0.0)
      {
        result.dtaudrho += (psi > 0.0 ? 1.0 : -1.0) * dgammadrho *
                           p.stress0.dot(BL * result.u) / (tau * e.ipmax);
      }
    }

    result.points.push_back(std::move(p));

    // 線形剛性行列
    MatrixXd B = MatrixXd::Zero(fem.voigt, e.numdof);
    MatrixXd D(fem.voigt, fem.voigt);

    linear.make(B, N, jac, e.eType, e.ipmax, X, ip);

    e.De(D, young, e.poisson());

    Ke_linear += B.transpose() * D * B * jac;
  }

  // 損傷を考慮した非線形内力
  const VectorXd force_nonlinear = (1.0 - damage) * force_nonlinear0;

  // 線形内力
  const VectorXd force_linear = Ke_linear * result.u;

  const double gamma = result.gamma;

  // 補間後の内力
  result.force = gamma * force_nonlinear + (1.0 - gamma * gamma) * force_linear;

  // 平衡方程式の損傷微分
  result.dRdD = -gamma * force_nonlinear0;

  if(derivatives)
  {
    // 補間後の接線剛性行列
    result.Ke =
        gamma * gamma * Ke_nonlinear + (1.0 - gamma * gamma) * Ke_linear;

    // 平衡方程式の密度微分
    result.dRdrho =
        result.ratio * result.force +
        dgammadrho * (force_nonlinear + gamma * Ke_nonlinear * result.u -
                      2.0 * gamma * force_linear);
  }

  return result;
}
void scatter(VectorXd &global, const VectorXd &local, const vector<int> &dofs)
{
  for(int s = 0; s < local.size(); ++s)
    if(dofs[s] >= 0 && dofs[s] < global.size())
      global(dofs[s]) += local(s);
}
VectorXd gather(const VectorXd &global, const vector<int> &dofs)
{
  VectorXd local = VectorXd::Zero(dofs.size());
  for(int s = 0; s < local.size(); ++s)
    if(dofs[s] >= 0 && dofs[s] < global.size())
      local(s) = global(dofs[s]);
  return local;
}
struct Partials
{
  double work = 0.0;
  vector<VectorXd> dWorkdu;
  vector<VectorXd> dWorkdD;
  VectorXd dWorkdrho;
};
Partials workPartials(FEM &fem, vector<FiniteNeoHookedamage> &element,
                      const vector<Node> &node, const DamageHistory &history,
                      const vector<double> &dgammadrho, bool derivatives)
{
  if(history.size() < 2)
    throw runtime_error(
        "Damage work requires initial and converged load states.");

  // 内部仕事と偏微分の初期化
  Partials work;

  work.dWorkdrho = VectorXd::Zero(fem.nelx);
  work.dWorkdu.assign(history.size(), VectorXd::Zero(fem.numeq));
  work.dWorkdD.assign(history.size(), VectorXd::Zero(fem.nelx));

  // 全要素について計算
  for(int nel = 0; nel < fem.nelx; ++nel)
  {
    // 初期状態
    ElementState previous = evaluate(fem, element[nel], node, history[0], nel,
                                     dgammadrho[nel], derivatives);

    // 全荷重ステップについて計算
    for(size_t n = 1; n < history.size(); ++n)
    {
      ElementState current = evaluate(fem, element[nel], node, history[n], nel,
                                      dgammadrho[nel], derivatives);

      VectorXd dWorkdu_prev = VectorXd::Zero(previous.u.size());
      VectorXd dWorkdu_curr = VectorXd::Zero(current.u.size());

      const double D_prev = history[n - 1].damage(nel);
      const double D_curr = history[n].damage(nel);

      // ガウス積分
      for(size_t ip = 0; ip < current.points.size(); ++ip)
      {
        const auto &gp_prev = previous.points[ip];
        const auto &gp_curr = current.points[ip];

        // ひずみ増分
        const VectorXd deltaE = gp_curr.strain - gp_prev.strain;

        // 損傷を考慮した平均応力
        const VectorXd S_avg = 0.5 * ((1.0 - D_prev) * gp_prev.stress0 +
                                      (1.0 - D_curr) * gp_curr.stress0);

        // ガウス積分の重み
        const double w_gauss = gp_curr.weight;

        // 内部仕事
        work.work += S_avg.dot(deltaE) * w_gauss;

        if(derivatives)
        {
          // 前荷重ステップの変位に対する偏微分
          dWorkdu_prev +=
              previous.gamma *
              (0.5 * (1.0 - D_prev) * gp_prev.stress0U.transpose() * deltaE -
               gp_prev.strainU.transpose() * S_avg) *
              w_gauss;

          // 現荷重ステップの変位に対する偏微分
          dWorkdu_curr +=
              current.gamma *
              (0.5 * (1.0 - D_curr) * gp_curr.stress0U.transpose() * deltaE +
               gp_curr.strainU.transpose() * S_avg) *
              w_gauss;

          // 損傷に対する偏微分
          work.dWorkdD[n - 1](nel) -=
              0.5 * gp_prev.stress0.dot(deltaE) * w_gauss;

          work.dWorkdD[n](nel) -= 0.5 * gp_curr.stress0.dot(deltaE) * w_gauss;

          // gammaの変化による平均応力の微分
          const VectorXd dSavgdrho =
              0.5 * dgammadrho[nel] *
              ((1.0 - D_prev) * gp_prev.stress0U * previous.u +
               (1.0 - D_curr) * gp_curr.stress0U * current.u);

          // gammaの変化によるひずみ増分の微分
          const VectorXd dDeltaEdrho =
              dgammadrho[nel] *
              (gp_curr.strainU * current.u - gp_prev.strainU * previous.u);

          // 物理密度に対する内部仕事の偏微分
          work.dWorkdrho(nel) +=
              (previous.ratio * S_avg.dot(deltaE) + dSavgdrho.dot(deltaE) +
               S_avg.dot(dDeltaEdrho)) *
              w_gauss;
        }
      }

      // 要素の変位微分を全体ベクトルに組み立てる
      if(derivatives)
      {
        scatter(work.dWorkdu[n - 1], dWorkdu_prev, previous.dofs);

        scatter(work.dWorkdu[n], dWorkdu_curr, current.dofs);
      }

      // 次の荷重ステップへ
      previous = std::move(current);
    }
  }

  return work;
}
struct DamageStep
{
  MatrixXd dDtcdDtcPrev;
  MatrixXd dDtcdtauFiltered;
  MatrixXd w_damage;

  VectorXd dDdeta;
};

vector<DamageStep> linearizeDamageHistory(FEM &fem,
                                          vector<FiniteNeoHookedamage> &element,
                                          const vector<Node> &node,
                                          const DamageHistory &history,
                                          const SparseMatrix<double> &w_filter)
{
  vector<DamageStep> damageHistory(history.size());

  // 引張・圧縮損傷の初期値
  MatrixXd Dtc = MatrixXd::Zero(fem.nelx, 2);

  for(size_t n = 1; n < history.size(); ++n)
  {
    auto &step = damageHistory[n];

    // 損傷に関する偏微分の初期化
    step.dDtcdDtcPrev = MatrixXd::Ones(fem.nelx, 2);
    step.dDtcdtauFiltered = MatrixXd::Zero(fem.nelx, 2);
    step.w_damage.resize(fem.nelx, 2);
    step.dDdeta.resize(fem.nelx);

    VectorXd tau_prev(fem.nelx);

    for(int e = 0; e < fem.nelx; ++e)
    {
      // 前荷重ステップの要素状態
      const auto previous =
          evaluate(fem, element[e], node, history[n - 1], e, 0.0, false);

      tau_prev(e) = previous.tau;

      // 非局所エネルギーノルム
      const double tauFiltered = history[n].tauFiltered(e);

      // 引張・圧縮の損傷進展則
      const std::array<DamageLawValue, 2> laws{
          evaluateDamageLaw(tauFiltered),
          compressionLaw(element[e], tauFiltered)};

      // 損傷履歴の更新と偏微分
      for(int branch = 0; branch < 2; ++branch)
      {
        const auto &law = laws[branch];

        if(law.trial > Dtc(e, branch))
        {
          Dtc(e, branch) = law.trial;

          step.dDtcdDtcPrev(e, branch) = 0.0;
          step.dDtcdtauFiltered(e, branch) = law.derivative;
        }
      }

      // 応力三軸度
      const double eta = previous.triax;

      // 引張・圧縮の重み
      constexpr double steepness = 20.0;

      const double w_tensile = 1.0 / (1.0 + exp(-steepness * eta));

      const double w_compression = 1.0 - w_tensile;

      step.w_damage(e, 0) = w_tensile;
      step.w_damage(e, 1) = w_compression;

      // 重みの応力三軸度に対する微分
      const double dw_tensiledeta = steepness * w_tensile * w_compression;

      // 引張・圧縮損傷
      const double D_tensile = Dtc(e, 0);
      const double D_compression = Dtc(e, 1);

      // 混合損傷の応力三軸度に対する偏微分
      step.dDdeta(e) = dw_tensiledeta * (D_tensile - D_compression);

      // 混合損傷
      const double D = w_tensile * D_tensile + w_compression * D_compression;

      // 保存された損傷履歴との一致を確認
      if(abs(history[n].damage(e) - D) > 1.e-10)
        throw runtime_error("Recorded damage differs from the weighted history "
                            "at load step " +
                            to_string(n) + ", element " + to_string(e) + ".");
    }

    // 非局所エネルギーノルムの一致を確認
    if((w_filter * tau_prev - history[n].tauFiltered).norm() >
       1.e-9 * max(1.0, history[n].tauFiltered.norm()))
      throw runtime_error(
          "Stored damage input differs from W*tau(u_previous).");
  }

  return damageHistory;
}
} // namespace

SparseMatrix<double>
damageFilterWeights(FEM &fem, const vector<FiniteNeoHookedamage> &element,
                    const vector<Node> &node, double radius)
{
  if(!std::isfinite(radius) || radius < 0.0)
    throw runtime_error("Invalid damage filter radius.");

  // 各要素の中心座標
  MatrixXd centers = MatrixXd::Zero(fem.nelx, fem.ndim);

  for(int e = 0; e < fem.nelx; ++e)
  {
    for(int i = 0; i < element[e].ne; ++i)
    {
      for(int d = 0; d < fem.ndim; ++d)
      {
        centers(e, d) += node[element[e].nodeID[i]].x[d] / element[e].ne;
      }
    }
  }

  vector<Triplet<double>> filterTriplets;

  // 各要素の近傍要素と重みを計算
  for(int e = 0; e < fem.nelx; ++e)
  {
    vector<pair<int, double>> neighbors;
    double w_sum = 0.0;

    for(int j = 0; j < fem.nelx; ++j)
    {
      const double distance = (centers.row(e) - centers.row(j)).norm();

      if(distance < radius)
      {
        const double w = radius - distance;

        neighbors.emplace_back(j, w);
        w_sum += w;
      }
    }

    // 重みの正規化
    if(w_sum > 0.0)
    {
      for(const auto &neighbor : neighbors)
      {
        const int j = neighbor.first;
        const double w = neighbor.second;

        filterTriplets.emplace_back(e, j, w / w_sum);
      }
    }
    else
    {
      filterTriplets.emplace_back(e, e, 1.0);
    }
  }

  // 非局所フィルタの重み行列
  SparseMatrix<double> w_filter(fem.nelx, fem.nelx);

  w_filter.setFromTriplets(filterTriplets.begin(), filterTriplets.end());

  return w_filter;
}

void initializeDamagePath(FEM &fem, vector<FiniteNeoHookedamage> &element,
                          vector<Node> &node)
{
  for(auto &e : element)
  {
    fill(e.D_all_.begin(), e.D_all_.end(), 0.0);
    fill(e.D_allTensile_.begin(), e.D_allTensile_.end(), 0.0);
    fill(e.D_allCompression_.begin(), e.D_allCompression_.end(), 0.0);
    fill(e.D_allSigned_.begin(), e.D_allSigned_.end(), 0.0);
    fill(e.tau_all_.begin(), e.tau_all_.end(), 0.0);
    // computeTau reads cached young_ before assigning its SIMP value. Prime
    // that cache at zero displacement using the unchanged element routine.
    vector<Triplet<double>> k, f, r;
    double product = 0.0;
    e.makeKeFint(k, f, r, fem, node, 0, product, 0.0, 0.0);
  }
}

DamageFrame captureDamageFrame(FEM &fem,
                               const vector<FiniteNeoHookedamage> &element,
                               const vector<Node> &node,
                               const vector<double> &tauFiltered)
{
  DamageFrame frame;

  frame.displacement.resize(node.size(), fem.ndim);
  frame.damage.resize(fem.nelx);
  frame.tauFiltered = VectorXd::Zero(fem.nelx);

  // 節点変位の保存
  for(size_t i = 0; i < node.size(); ++i)
    for(int j = 0; j < fem.ndim; ++j)
      frame.displacement(i, j) = node[i].val[j];

  // 損傷と非局所エネルギーノルムの保存
  for(int e = 0; e < fem.nelx; ++e)
  {
    frame.damage(e) = element[e].D_all_[0];

    if(!tauFiltered.empty())
      frame.tauFiltered(e) = tauFiltered[e];
  }

  return frame;
}

double damageWork(FEM &fem, vector<FiniteNeoHookedamage> &element,
                  const vector<Node> &node, const DamageHistory &history)
{
  return workPartials(fem, element, node, history,
                      vector<double>(element.size(), 0.0), false)
      .work;
}

void sensitivity(FEM &fem, vector<FiniteNeoHookedamage> &element,
                 const vector<Node> &node, Optimize &optim, double V0,
                 const vector<double> &dgammadrho, const DamageHistory &history,
                 const SparseMatrix<double> &w_filter)
{
  if(V0 <= 0.0)
    throw runtime_error("Invalid volume.");

  if(dgammadrho.size() != element.size())
    throw runtime_error("Invalid gamma derivative.");

  if(w_filter.rows() != fem.nelx || w_filter.cols() != fem.nelx)
    throw runtime_error("Invalid damage filter.");

  // 内部仕事とその偏微分
  auto work = workPartials(fem, element, node, history, dgammadrho, true);

  // 損傷履歴に関する偏微分
  const auto damageHistory =
      linearizeDamageHistory(fem, element, node, history, w_filter);

  // 目的関数の直接偏微分
  VectorXd dfdrho = -work.dWorkdrho;

  // 履歴伝達項の初期化
  MatrixXd future_Dtc = MatrixXd::Zero(fem.nelx, 2);
  VectorXd future_tau = VectorXd::Zero(fem.nelx);
  VectorXd future_eta = VectorXd::Zero(fem.nelx);
  vector<Triplet<double>> Ktriplets;
  vector<ElementState> state;

  for(int n = static_cast<int>(history.size()) - 1; n >= 1; --n)
  {
    cout << "Sensitivity: backward load step " << n << "/" << history.size() - 1
         << endl;

    const auto &step = damageHistory[n];

    // 随伴方程式の右辺
    VectorXd rhs = work.dWorkdu[n];

    vector<Triplet<double>> Ktriplets;
    vector<ElementState> state;

    for(int e = 0; e < fem.nelx; ++e)
    {
      // 荷重ステップnにおける要素の状態と偏微分
      state.push_back(
          evaluate(fem, element[e], node, history[n], e, dgammadrho[e], true));

      const auto &s = state.back();

      // 履歴依存性による右辺への寄与
      scatter(rhs, future_tau(e) * s.dtaudu + future_eta(e) * s.detadu, s.dofs);

      // 全体接線剛性行列の組み立て
      for(int i = 0; i < s.Ke.rows(); ++i)
      {
        if(s.dofs[i] < 0 || s.dofs[i] >= fem.numeq)
          continue;

        for(int j = 0; j < s.Ke.cols(); ++j)
        {
          if(s.dofs[j] < 0 || s.dofs[j] >= fem.numeq)
            continue;

          Ktriplets.emplace_back(s.dofs[i], s.dofs[j], s.Ke(i, j));
        }
      }
    }

    // 全体接線剛性行列の作成
    SparseMatrix<double> K(fem.numeq, fem.numeq);
    K.setFromTriplets(Ktriplets.begin(), Ktriplets.end());

    // 変位に関する随伴変数
    VectorXd lambda_U = VectorXd::Zero(fem.numeq);

    if(fem.numeq > 0)
    {
      SparseMatrix<double> Kt = K.transpose();

      SparseLU<SparseMatrix<double>> solver;
      solver.compute(Kt);

      if(solver.info() != Success)
        throw runtime_error("Damage adjoint factorization failed.");

      // 随伴方程式を解く
      lambda_U = solver.solve(rhs);

      if(solver.info() != Success || !lambda_U.allFinite() ||
         (Kt * lambda_U - rhs).norm() > 1.e-8 * max(1.0, rhs.norm()))
        throw runtime_error("Damage adjoint linear residual check failed.");
    }

    // 混合損傷に関する随伴変数
    VectorXd lambda_D = work.dWorkdD[n];

    for(int e = 0; e < fem.nelx; ++e)
    {
      // 要素ごとの変位随伴変数
      const VectorXd lambda_Ue = gather(lambda_U, state[e].dofs);

      // 混合損傷の随伴変数の計算
      lambda_D(e) -= state[e].dRdD.dot(lambda_Ue);

      // 平衡方程式による設計感度の加算
      dfdrho(e) += state[e].dRdrho.dot(lambda_Ue);
    }

    // 引張・圧縮損傷に関する随伴変数
    MatrixXd lambda_Dtc(fem.nelx, 2);

    for(int e = 0; e < fem.nelx; ++e)
    {
      double w_tensile = step.w_damage(e, 0);
      double w_compression = step.w_damage(e, 1);

      lambda_Dtc(e, 0) = future_Dtc(e, 0) + w_tensile * lambda_D(e);

      lambda_Dtc(e, 1) = future_Dtc(e, 1) + w_compression * lambda_D(e);
    }

    // 損傷履歴を前荷重ステップへ伝達
    VectorXd tauMultiplier(fem.nelx);

    for(int e = 0; e < fem.nelx; ++e)
    {
      future_Dtc(e, 0) = step.dDtcdDtcPrev(e, 0) * lambda_Dtc(e, 0);

      future_Dtc(e, 1) = step.dDtcdDtcPrev(e, 1) * lambda_Dtc(e, 1);

      tauMultiplier(e) = step.dDtcdtauFiltered(e, 0) * lambda_Dtc(e, 0) +
                         step.dDtcdtauFiltered(e, 1) * lambda_Dtc(e, 1);

      future_eta(e) = step.dDdeta(e) * lambda_D(e);
    }

    // 非局所フィルタによる要素間の依存性
    future_tau = w_filter.transpose() * tauMultiplier;

    // 損傷履歴による設計感度の加算
    for(int e = 0; e < fem.nelx; ++e)
    {
      const auto previous = evaluate(fem, element[e], node, history[n - 1], e,
                                     dgammadrho[e], true);

      dfdrho(e) -=
          future_tau(e) * previous.dtaudrho + future_eta(e) * previous.detadrho;
    }
  }

  // 感度の異常値確認
  if(!dfdrho.allFinite())
    throw runtime_error("Nonfinite full-history design sensitivity.");

  // 目的関数
  optim.object_f = -work.work;

  // 目的関数と体積制約の感度
  for(int e = 0; e < fem.nelx; ++e)
  {
    optim.dfds[e] = dfdrho(e);
    optim.dgds[e] = element[e].volume / V0;
  }
}
} // namespace opt_finite_strain
} // namespace icarat
