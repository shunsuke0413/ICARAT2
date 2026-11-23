#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace projection_beta
{
// All elements in this sample are design elements (one MMA variable per element).
// Pass only design-element projected densities if passive regions are introduced.
inline double grayLevel(const std::vector<double> &projected)
{
  if(projected.empty())
    throw std::runtime_error("Gray-level indicator requires design elements.");
  double sum = 0.0;
  for(double rho : projected)
  {
    if(!std::isfinite(rho) || rho < 0.0 || rho > 1.0)
      throw std::runtime_error("Gray-level indicator: projected density outside [0,1].");
    sum += rho * (1.0 - rho);
  }
  return 400.0 * (sum / projected.size());
}

class Update
{
public:
  Update(std::string mode, double initialBeta, int interval, double multiplier)
      : mode_(std::move(mode)), interval_(interval), multiplier_(multiplier),
        beta_(mode_ == "phase1" ? 1.0 : initialBeta)
  {
    if(mode_ != "fixed" && mode_ != "interval" && mode_ != "phase1")
      throw std::runtime_error("beta_update must be fixed, interval or phase1.");
    if(!std::isfinite(beta_) || beta_ <= 0.0)
      throw std::runtime_error("Initial beta must be finite and positive.");
    if(mode_ == "interval" && (beta_ > betaMax || interval_ < 1 ||
        !std::isfinite(multiplier_) || multiplier_ <= 1.0))
      throw std::runtime_error("interval requires beta <= 100, beta_interval >= 1 and beta_multiplier > 1.");
  }

  double value() const { return beta_; }

  void initialize(double gray)
  {
    if(mode_ != "phase1" || initialized_)
      return;
    // Eq. (15) assumes positive alpha: M(1) > 1, with beta(1) = 1.
    if(!std::isfinite(gray) || gray > 100.0 || gray <= 1.0 ||
       std::log(gray) <= logTolerance)
      throw std::runtime_error("Phase 1 Eq. (15) is inapplicable: initial projected M_nd=" +
          std::to_string(gray) + "; require 1 < M_nd <= 100 and log(M_nd) > 1e-12. No fallback update used.");
    initialGray_ = gray;
    alpha_ = std::log(betaMax) / std::log(initialGray_);
    initialized_ = true;
  }

  // Call once between accepted optimization loops, after logging the used beta.
  double advance(int completedStep, double gray)
  {
    if(mode_ == "interval" && completedStep % interval_ == 0)
      beta_ = beta_ >= betaMax / multiplier_ ? betaMax : beta_ * multiplier_;
    else if(mode_ == "phase1")
    {
      if(!initialized_)
        throw std::runtime_error("Phase 1 initial gray-level indicator not initialized.");
      if(!std::isfinite(gray) || gray < 0.0 || gray > 100.0)
        throw std::runtime_error("Phase 1 requires finite M_nd in [0,100].");
      // Log-domain evaluation of Eq. (15), with only the requested upper cap.
      // M <= 1 already gives beta >= 100, including the zero-density limit.
      if(gray <= 1.0)
        beta_ = betaMax;
      else
      {
        const double logBeta = alpha_ * (std::log(initialGray_) - std::log(gray));
        beta_ = std::exp(std::min(std::log(betaMax), logBeta));
      }
      if(!std::isfinite(beta_) || beta_ <= 0.0)
        throw std::runtime_error("Phase 1 produced invalid beta.");
    }
    return beta_;
  }

private:
  static constexpr double betaMax = 100.0;
  static constexpr double logTolerance = 1.0e-12;
  std::string mode_;
  int interval_;
  double multiplier_, beta_;
  double initialGray_ = 0.0, alpha_ = 0.0;
  bool initialized_ = false;
};
} // namespace projection_beta
