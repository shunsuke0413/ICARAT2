#include "opt_finite_strain.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace icarat
{
namespace opt_finite_strain
{
using namespace Eigen;
using namespace std;

void fdm(FEM &fem, vector<FiniteNeoHookedamage> &element, vector<Node> &node,
         Force &force, ValueNR &dis, Optimize &optim,
         Filter<FiniteNeoHookedamage, Node> &filter, int numstep,
         const SparseMatrix<double> &weights, double beta, double V0)
{
  // 元の解析状態を保存
  const auto originalElement = element;
  const auto originalNode = node;
  const auto originalForce = force;
  const auto originalDis = dis;
  const auto originalOptim = optim;

  // 元の解析状態に戻す
  auto restore = [&]()
  {
    element = originalElement;
    node = originalNode;
    force = originalForce;
    dis = originalDis;
    optim = originalOptim;

    filter.densityFilter(optim.design_s, false);
  };

  // 再解析の結果
  struct Result
  {
    double objective;
    double volume;
  };

  // 指定した設計変数で再解析
  auto reanalyze = [&](const vector<double> &design)
  {
    restore();

    // 密度フィルタとHeaviside射影
    auto filtered = filter.densityFilter(design, false);
    auto rho = filter.threshold(filtered, beta, 0.5);

    for(int e = 0; e < fem.nelx; ++e)
    {
      rho[e] = clamp(rho[e], 1.e-4, 1.0);
      element[e].setDesignS(rho[e]);
    }

    // gammaの計算
    auto gamma = filter.threshold(rho, 50.0, 0.1);

    for(int e = 0; e < fem.nelx; ++e)
    {
      gamma[e] = clamp(gamma[e], 1.e-4, 1.0);
      element[e].setGamma(gamma[e]);
    }

    // NR法の初期化
    NewtonRaphson<FiniteNeoHookedamage, Node> computation(
        fem, element, node, force, dis, numstep, {}, {});

    computation.initialization();
    initializeDamagePath(fem, element, node);

    // 初期状態の保存
    DamageHistory history;
    history.push_back(captureDamageFrame(fem, element, node));

    vector<double> triaxiality;

    // 全荷重ステップの再解析
    for(int n = 1; n <= numstep; ++n)
    {
      auto tau = computation.tau(triaxiality);
      auto tauFiltered = filter.tauFilter(tau);

      force.fext = static_cast<double>(n) * force.fext_org / numstep;

      int iterations = computation.solve(n, numstep, 1.e-10, 100, "Eigen_LDLT",
                                         0, tauFiltered, triaxiality);

      if(iterations >= 100)
        throw runtime_error("FDM analysis did not converge.");

      history.push_back(captureDamageFrame(fem, element, node, tauFiltered));
    }

    // 目的関数の計算
    double objective = -damageWork(fem, element, node, history);

    // 体積制約の計算
    double volume = -1.0;

    for(int e = 0; e < fem.nelx; ++e)
      volume += element[e].design_s() * element[e].volume / V0;

    return Result{objective, volume};
  };

  try
  {
    // CSVファイルの作成
    ofstream comparison("sensitivity_comparison.csv");

    if(!comparison)
      throw runtime_error("Cannot open comparison CSV.");

    comparison << "element,h,adjoint,finite_difference,"
               << "relative_error,volume_adjoint,"
               << "volume_finite_difference\n";

    comparison << setprecision(17);

    // 摂動前の目的関数と体積制約
    const Result baseline = reanalyze(originalOptim.design_s);

    // 元の目的関数との一致確認
    cout << "Original objective = " << originalOptim.object_f << endl;

    cout << "Reanalyzed objective = " << baseline.objective << endl;

    if(abs(baseline.objective - originalOptim.object_f) >
       1.e-7 * max(1.0, abs(baseline.objective)))
    {
      throw runtime_error("Baseline objective mismatch.");
    }

    // 全要素について前進差分近似
    for(int e = 0; e < fem.nelx; ++e)
    {
      for(double h : {1.e-5, 1.e-6})
      {
        auto design = originalOptim.design_s;

        double delta = h;

        // 上限を超える場合は後退差分
        if(design[e] + h > originalOptim.xmax[e])
          delta = -h;

        // 設計変数の摂動
        design[e] += delta;

        // 全荷重ステップの再解析
        Result result = reanalyze(design);

        // 目的関数の有限差分感度
        double fd = (result.objective - baseline.objective) / delta;

        // 体積制約の有限差分感度
        double fdVolume = (result.volume - baseline.volume) / delta;

        // 随伴法による感度
        double adjoint = originalOptim.dfds[e];
        double adjointVolume = originalOptim.dgds[e];

        // 相対誤差
        double error =
            abs(fd - adjoint) / max(1.e-10, max(abs(fd), abs(adjoint)));

        // 目的関数の感度の一致確認
        if(error > 2.e-3)
        {
          cout << "Warning: sensitivity mismatch."
               << " element = " << e << " h = " << h << " error = " << error
               << endl;
        }

        // 体積制約の感度の一致確認
        double volumeError =
            abs(fdVolume - adjointVolume) /
            max(1.e-10, max(abs(fdVolume), abs(adjointVolume)));

        if(volumeError > 2.e-4)
        {
          cout << "Warning: volume sensitivity mismatch."
               << " element = " << e << " h = " << h
               << " error = " << volumeError << endl;
        }

        // CSV出力
        comparison << e << "," << h << "," << adjoint << "," << fd << ","
                   << error << "," << adjointVolume << "," << fdVolume << endl;

        // ターミナル出力
        cout << "element = " << e << "  h = " << h << "  adjoint = " << adjoint
             << "  FDM = " << fd << "  error = " << error << endl;
      }
    }

    restore();
  }
  catch(...)
  {
    restore();
    throw;
  }
}

} // namespace opt_finite_strain
} // namespace icarat