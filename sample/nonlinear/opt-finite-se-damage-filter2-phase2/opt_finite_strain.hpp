#pragma once
#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

#include "filter.hpp"
#include "neo_hooke_damage.hpp"
#include "newton_raphson.hpp"
#include <io/boundary_condition_icarat.hpp>
#include <io/export_graph.hpp>
#include <io/export_vtk.hpp>
#include <io/file_reader.hpp>
#include <io/mesh_icarat.hpp>
#include <optimization/opt-solver/MMASolver.hpp>
#include <optimization/opt_base.hpp>

namespace icarat
{
namespace opt_finite_strain
{
// Converged states, including the undeformed state at index zero.
// tauInput[n] drives D[n] and is evaluated from displacement[n-1].
struct DamageFrame
{
  Eigen::MatrixXd displacement;
  Eigen::VectorXd damage;
  Eigen::VectorXd tauInput;
};
using DamageHistory = std::vector<DamageFrame>;

// 変位を与える拘束節点と、圧縮抵抗を正にする符号を保持する。
struct ReactionControl
{
  std::vector<int> nodes;
  std::vector<int> steps;
  std::vector<int> lowerSteps;
  std::vector<int> incrementSteps;
  double incrementLimit = 1.0;
  int direction = 1;
  double sign = -1.0;
  double limit = 80.0;
  double lowerLimit = 0.0; // 0なら下限制約を無効にする。

  size_t forceConstraintCount() const { return steps.size() + lowerSteps.size(); }
  size_t constraintCount() const { return forceConstraintCount() + 2 * incrementSteps.size(); }
  bool isIncrement(size_t c) const { return c >= forceConstraintCount(); }
  bool isIncrementUpper(size_t c) const
  {
    return c >= forceConstraintCount() + incrementSteps.size();
  }
  bool isLower(size_t c) const { return c >= steps.size() && !isIncrement(c); }
  int constraintStep(size_t c) const
  {
    if(isIncrement(c))
      return incrementSteps.at((c - forceConstraintCount()) % incrementSteps.size());
    return isLower(c) ? lowerSteps.at(c - steps.size()) : steps.at(c);
  }
  double constraintScale(size_t c) const
  {
    if(isIncrement(c))
      return isIncrementUpper(c) ? 1.0 / limit : -1.0 / limit;
    return isLower(c) ? -1.0 / lowerLimit : 1.0 / limit;
  }
  const char *constraintType(size_t c) const
  {
    if(isIncrement(c))
      return isIncrementUpper(c) ? "increment_upper" : "increment_lower";
    return isLower(c) ? "lower" : "upper";
  }
  double constraintForce(size_t c, const std::vector<double> &forces) const
  {
    const int n = constraintStep(c);
    return forces.at(n) - (isIncrement(c) ? forces.at(n - 1) : 0.0);
  }
  double constraintValue(size_t c, const std::vector<double> &forces) const
  {
    // 増分は -deltaF/limit <= 0 と (deltaF-epsilon)/limit <= 0。
    const double offset = isIncrement(c)
        ? (isIncrementUpper(c) ? -incrementLimit / limit : 0.0)
        : (isLower(c) ? 1.0 : -1.0);
    return constraintScale(c) * constraintForce(c, forces) + offset;
  }

};

double compressionReaction(const std::vector<Node> &node,
                           const ReactionControl &control);
std::vector<double> reactionHistory(
    FEM &fem, std::vector<FiniteNeoHookedamage> &element,
    const std::vector<Node> &node, const DamageHistory &history,
    const ReactionControl &control);
void reactionSensitivity(
    FEM &fem, std::vector<FiniteNeoHookedamage> &element,
    const std::vector<Node> &node, Optimize &optim,
    const std::vector<double> &fil_gamma, const DamageHistory &history,
    const Eigen::SparseMatrix<double> &weights, const ReactionControl &control);

Eigen::SparseMatrix<double> damageFilterWeights(
    FEM &fem, const std::vector<FiniteNeoHookedamage> &element,
    const std::vector<Node> &node, double radius);
void initializeDamagePath(FEM &fem, std::vector<FiniteNeoHookedamage> &element,
                          std::vector<Node> &node);
DamageFrame captureDamageFrame(
    FEM &fem, const std::vector<FiniteNeoHookedamage> &element,
    const std::vector<Node> &node, const std::vector<double> &tauInput = {});
double damageWork(FEM &fem, std::vector<FiniteNeoHookedamage> &element,
                  const std::vector<Node> &node, const DamageHistory &history);
void sensitivity(FEM &fem, std::vector<FiniteNeoHookedamage> &element,
                 const std::vector<Node> &node, Optimize &optim, double V0,
                 const std::vector<double> &fil_gamma,
                 const DamageHistory &history,
                 const Eigen::SparseMatrix<double> &weights);
void fdm(FEM &fem, std::vector<FiniteNeoHookedamage> &element,
         std::vector<Node> &node, Force &force, ValueNR &dis, Optimize &optim,
         Filter<FiniteNeoHookedamage, Node> &filter, int numstep,
         const Eigen::SparseMatrix<double> &weights, double beta, double V0,
         const ReactionControl &control);
// Local derivative, filter, and coupled/reduced-system checks; no files written.
void verifyDamageDerivatives(FEM &fem,
                            std::vector<FiniteNeoHookedamage> &element,
                            const std::vector<Node> &node,
                            const DamageHistory &history,
                            const Eigen::SparseMatrix<double> &weights,
                            const std::vector<double> &fil_gamma);
} // namespace opt_finite_strain
} // namespace icarat
