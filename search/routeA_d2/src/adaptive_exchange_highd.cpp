#include <glpk.h>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

using Real = long double;
using HighReal =
    boost::multiprecision::number<
        boost::multiprecision::cpp_dec_float<60>>;

struct Options {
  int dimension = 0;
  int degree = 0;
  Real target_rho = 0;
  Real target_t = 0;
  int threads = 4;
  int base_nodes = 0;
  int scan_nodes = 16384;
  int max_exchange_rounds = 24;
  int max_new_cuts = 1024;
  Real zero_margin = 1e-9L;
  Real top_floor = 0;
  int method = 0;
  bool scale = false;
  bool presolve = false;
  bool normalize_at_point = false;
  bool mp_scan = false;
  int start = 0;
  std::string output_path;
};

struct Candidate {
  Real margin = -std::numeric_limits<Real>::infinity();
  Real objective_component = 0;
  bool lp_optimal = false;
  int exchange_rounds = 0;
  int cut_count = 0;
  Real u0 = 0;
  Real umax = 0;
  Real p0 = 0;
  Real integral = 0;
  std::vector<Real> coefficients;
  std::vector<Real> contacts;
  std::vector<Real> contact_slacks;
  std::vector<Real> active_cuts;
  bool origin_active = false;
  bool top_bound_active = false;
  bool margin_bound_active = false;
};

struct ScanResult {
  Real min_u = 0;
  Real min_p = std::numeric_limits<Real>::infinity();
  Real min_relative_slack = std::numeric_limits<Real>::infinity();
  std::vector<Real> negative_nodes;
  std::vector<Real> minima;
  std::vector<Real> minimum_values;
  std::vector<Real> relative_slacks;
};

void PrintUsage(const char* program) {
  std::cerr
      << "Usage: " << program << " --dimension D --degree DEG --rho RHO "
      << "--out FILE [options]\n"
      << "Required:\n"
      << "  --dimension D     Even target dimension\n"
      << "  --degree DEG      Even polynomial degree in [24, 512]\n"
      << "  --rho RHO         Positive target radius\n"
      << "  --t-cutoff T      d=2 cutoff t=2u (alternative to --rho)\n"
      << "  --out FILE        Candidate JSON output\n"
      << "Options:\n"
      << "  --threads N       OpenMP threads, hard capped at 4\n"
      << "  --base-nodes N    Initial LP nodes (default: max(256, 8*degree))\n"
      << "  --scan-nodes N    Continuous-scan nodes (default: 16384)\n"
      << "  --rounds N        Exchange-round limit (default: 24)\n"
      << "  --max-new-cuts N  Locality-diverse cuts per exchange (default: 1024)\n"
      << "  --zero-margin X   Strict P(0) LP margin (default: 1e-9)\n"
      << "  --top-floor X     Nonnegative leading LP lower bound (default: 0)\n"
      << "  --method M        GLPK simplex: dual, primal, or dual-primal\n"
      << "  --scale           Equilibrate GLPK rows and columns\n"
      << "  --presolve        Enable GLPK presolve\n"
      << "  --normalize-at-point  Fix P(u0+1/2)=1 instead of tail integral\n"
      << "  --mp-scan          Evaluate exchange contacts at 60 decimal digits\n"
      << "  --start N         Deterministic grid variant\n";
}

Real ParseReal(const std::string& text, const std::string& name) {
  std::size_t consumed = 0;
  Real value = std::stold(text, &consumed);
  if (consumed != text.size() || !std::isfinite(value)) {
    throw std::runtime_error("invalid " + name + ": " + text);
  }
  return value;
}

int ParseInt(const std::string& text, const std::string& name) {
  std::size_t consumed = 0;
  long value = std::stol(text, &consumed);
  if (consumed != text.size() || value < std::numeric_limits<int>::min() ||
      value > std::numeric_limits<int>::max()) {
    throw std::runtime_error("invalid " + name + ": " + text);
  }
  return static_cast<int>(value);
}

Options ParseOptions(int argc, char** argv) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string key = argv[i];
    if (key == "--help" || key == "-h") {
      PrintUsage(argv[0]);
      std::exit(0);
    }
    if (key == "--scale") {
      options.scale = true;
      continue;
    }
    if (key == "--presolve") {
      options.presolve = true;
      continue;
    }
    if (key == "--normalize-at-point") {
      options.normalize_at_point = true;
      continue;
    }
    if (key == "--mp-scan") {
      options.mp_scan = true;
      continue;
    }
    if (i + 1 >= argc) {
      throw std::runtime_error("missing value for " + key);
    }
    const std::string value = argv[++i];
    if (key == "--dimension") {
      options.dimension = ParseInt(value, key);
    } else if (key == "--degree") {
      options.degree = ParseInt(value, key);
    } else if (key == "--rho") {
      options.target_rho = ParseReal(value, key);
    } else if (key == "--t-cutoff") {
      options.target_t = ParseReal(value, key);
    } else if (key == "--threads") {
      options.threads = ParseInt(value, key);
    } else if (key == "--base-nodes") {
      options.base_nodes = ParseInt(value, key);
    } else if (key == "--scan-nodes") {
      options.scan_nodes = ParseInt(value, key);
    } else if (key == "--rounds") {
      options.max_exchange_rounds = ParseInt(value, key);
    } else if (key == "--max-new-cuts") {
      options.max_new_cuts = ParseInt(value, key);
    } else if (key == "--zero-margin") {
      options.zero_margin = ParseReal(value, key);
    } else if (key == "--top-floor") {
      options.top_floor = ParseReal(value, key);
    } else if (key == "--method") {
      if (value == "dual") {
        options.method = 1;
      } else if (value == "primal") {
        options.method = 2;
      } else if (value == "dual-primal") {
        options.method = 0;
      } else {
        throw std::runtime_error("unknown simplex method: " + value);
      }
    } else if (key == "--start") {
      options.start = ParseInt(value, key);
    } else if (key == "--out") {
      options.output_path = value;
    } else {
      throw std::runtime_error("unknown option: " + key);
    }
  }

  if (options.dimension <= 0 || options.dimension % 2 != 0) {
    throw std::runtime_error("dimension must be a positive even integer");
  }
  if (options.degree < 24 || options.degree > 512 ||
      options.degree % 2 != 0) {
    throw std::runtime_error("degree must be an even integer in [24, 512]");
  }
  if (!(options.target_rho > 0) && !(options.target_t > 0)) {
    throw std::runtime_error("one of rho and t-cutoff must be positive");
  }
  if (options.target_t > 0 && options.dimension != 2) {
    throw std::runtime_error("t-cutoff is implemented only for dimension 2");
  }
  if (options.threads < 1 || options.threads > 4) {
    throw std::runtime_error("threads must be in [1, 4]");
  }
  if (options.base_nodes == 0) {
    options.base_nodes = std::max(256, 8 * options.degree);
  }
  if (options.base_nodes < 32) {
    throw std::runtime_error("base-nodes must be at least 32");
  }
  if (options.scan_nodes < 256) {
    throw std::runtime_error("scan-nodes must be at least 256");
  }
  if (options.max_exchange_rounds < 1 || options.max_exchange_rounds > 100) {
    throw std::runtime_error("rounds must be in [1, 100]");
  }
  if (options.max_new_cuts < 1 || options.max_new_cuts > 65536) {
    throw std::runtime_error("max-new-cuts must be in [1, 65536]");
  }
  if (!(options.zero_margin > 0)) {
    throw std::runtime_error("zero-margin must be positive");
  }
  if (options.top_floor < 0 || !std::isfinite(options.top_floor)) {
    throw std::runtime_error("top-floor must be finite and nonnegative");
  }
  if (options.output_path.empty()) {
    throw std::runtime_error("--out is required");
  }
  return options;
}

Real Pi() {
  return std::acos(-1.0L);
}

std::vector<Real> LaguerreTable(Real x, Real alpha, int max_degree) {
  std::vector<Real> values(static_cast<std::size_t>(max_degree) + 1);
  values[0] = 1;
  if (max_degree == 0) {
    return values;
  }
  values[1] = alpha + 1 - x;
  for (int k = 1; k < max_degree; ++k) {
    values[static_cast<std::size_t>(k + 1)] =
        ((2 * k + 1 + alpha - x) * values[static_cast<std::size_t>(k)] -
         (k + alpha) * values[static_cast<std::size_t>(k - 1)]) /
        static_cast<Real>(k + 1);
  }
  return values;
}

std::vector<Real> EvenBasis(Real u, Real alpha, int degree) {
  const auto values = LaguerreTable(2 * u, alpha, degree);
  std::vector<Real> result(static_cast<std::size_t>(degree / 2) + 1);
  for (int i = 0; i <= degree / 2; ++i) {
    result[static_cast<std::size_t>(i)] =
        values[static_cast<std::size_t>(2 * i)];
  }
  return result;
}

std::vector<Real> EvenDerivativeBasis(Real u, Real alpha, int degree) {
  std::vector<Real> result(static_cast<std::size_t>(degree / 2) + 1, 0);
  if (degree == 0) {
    return result;
  }
  const auto raised = LaguerreTable(2 * u, alpha + 1, degree - 1);
  for (int i = 1; i <= degree / 2; ++i) {
    result[static_cast<std::size_t>(i)] =
        -2 * raised[static_cast<std::size_t>(2 * i - 1)];
  }
  return result;
}

Real Dot(const std::vector<Real>& left, const std::vector<Real>& right) {
  if (left.size() != right.size()) {
    throw std::runtime_error("dot product size mismatch");
  }
  Real sum = 0;
  for (std::size_t i = 0; i < left.size(); ++i) {
    sum += left[i] * right[i];
  }
  return sum;
}

Real RowNorm(const std::vector<Real>& row) {
  Real result = 0;
  for (const Real value : row) {
    result = std::max(result, std::fabs(value));
  }
  return result;
}

std::vector<HighReal> LaguerreTableMP(Real x_value, Real alpha_value,
                                     int max_degree) {
  const HighReal x = x_value;
  const HighReal alpha = alpha_value;
  std::vector<HighReal> values(
      static_cast<std::size_t>(max_degree) + 1, HighReal(0));
  values[0] = 1;
  if (max_degree == 0) {
    return values;
  }
  values[1] = alpha + 1 - x;
  for (int k = 1; k < max_degree; ++k) {
    values[static_cast<std::size_t>(k + 1)] =
        ((2 * k + 1 + alpha - x) *
             values[static_cast<std::size_t>(k)] -
         (k + alpha) * values[static_cast<std::size_t>(k - 1)]) /
        (k + 1);
  }
  return values;
}

std::vector<HighReal> EvenBasisMP(Real u, Real alpha, int degree) {
  const auto values = LaguerreTableMP(2 * u, alpha, degree);
  std::vector<HighReal> result(
      static_cast<std::size_t>(degree / 2) + 1);
  for (int i = 0; i <= degree / 2; ++i) {
    result[static_cast<std::size_t>(i)] =
        values[static_cast<std::size_t>(2 * i)];
  }
  return result;
}

std::vector<HighReal> EvenDerivativeBasisMP(Real u, Real alpha, int degree) {
  std::vector<HighReal> result(
      static_cast<std::size_t>(degree / 2) + 1, HighReal(0));
  if (degree == 0) {
    return result;
  }
  const auto raised = LaguerreTableMP(2 * u, alpha + 1, degree - 1);
  for (int i = 1; i <= degree / 2; ++i) {
    result[static_cast<std::size_t>(i)] =
        -2 * raised[static_cast<std::size_t>(2 * i - 1)];
  }
  return result;
}

HighReal HighDot(const std::vector<Real>& coefficients,
                 const std::vector<HighReal>& values) {
  if (coefficients.size() != values.size()) {
    throw std::runtime_error("high-precision dot product size mismatch");
  }
  HighReal sum = 0;
  for (std::size_t i = 0; i < values.size(); ++i) {
    sum += HighReal(coefficients[i]) * values[i];
  }
  return sum;
}

HighReal HighRowNorm(const std::vector<HighReal>& row) {
  HighReal result = 0;
  for (const auto& value : row) {
    const HighReal magnitude = boost::multiprecision::abs(value);
    if (magnitude > result) {
      result = magnitude;
    }
  }
  return result;
}

std::vector<Real> MakeNodes(Real u0, Real umax, int count, int variant) {
  if (count < 2 || !(umax > u0)) {
    throw std::runtime_error("invalid node interval");
  }
  std::vector<Real> nodes;
  nodes.reserve(static_cast<std::size_t>(count) + 8);
  const Real width = umax - u0;
  for (int k = 0; k < count; ++k) {
    const Real v =
        static_cast<Real>(k) / static_cast<Real>(count - 1);
    Real transformed = v;
    if (k % 3 == 1) {
      transformed = std::pow(v, 2);
    } else if (k % 3 == 2) {
      const Real log_delta =
          std::log(width) - std::log(std::max<Real>(1e-8L, u0));
      transformed = std::expm1(log_delta * v) /
                    std::expm1(log_delta);
    }
    if ((variant & 1) != 0) {
      transformed = 1 - std::pow(1 - transformed, 1.25L);
    }
    if ((variant & 2) != 0) {
      const Real jitter =
          std::sin(static_cast<Real>(17 * (k + 1) + 11 * variant)) *
          0.15L / static_cast<Real>(count);
      transformed = std::clamp(transformed + jitter, 0.0L, 1.0L);
    }
    nodes.push_back(u0 + width * transformed);
  }
  nodes.push_back(u0);
  nodes.push_back(umax);
  std::sort(nodes.begin(), nodes.end());
  nodes.erase(
      std::unique(nodes.begin(), nodes.end(),
                  [](Real a, Real b) {
                    return std::fabs(a - b) <=
                           8 * std::numeric_limits<Real>::epsilon() *
                               std::max<Real>(1, std::fabs(a));
                  }),
      nodes.end());
  return nodes;
}

std::pair<Real, Real> EvaluatePolynomialAndDerivative(
    const std::vector<Real>& coefficients, Real alpha, Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  const auto values = EvenBasis(u, alpha, degree);
  const auto derivatives = EvenDerivativeBasis(u, alpha, degree);
  return {Dot(coefficients, values), Dot(coefficients, derivatives)};
}

Real EvaluatePolynomial(const std::vector<Real>& coefficients, Real alpha,
                        Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  return Dot(coefficients, EvenBasis(u, alpha, degree));
}

Real EvaluateDerivative(const std::vector<Real>& coefficients, Real alpha,
                        Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  return Dot(coefficients, EvenDerivativeBasis(u, alpha, degree));
}

Real RelativeSlack(const std::vector<Real>& coefficients, Real alpha, Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  const auto values = EvenBasis(u, alpha, degree);
  const Real norm = RowNorm(values);
  if (!(norm > 0)) {
    return std::numeric_limits<Real>::infinity();
  }
  return Dot(coefficients, values) / norm;
}

std::vector<Real> TailMoments(Real u0, Real alpha, int degree) {
  std::vector<Real> full_moments(static_cast<std::size_t>(degree) + 1, 0);
  full_moments[0] = std::exp(-u0);
  const Real a_value = -(alpha + 1 + 2 * u0);
  const Real b_value = 2 + 2 * u0;
  const Real c_value = -(alpha + 1);
  for (int n = 0; n < degree; ++n) {
    Real numerator =
        (static_cast<Real>(n) + a_value) *
        full_moments[static_cast<std::size_t>(n)];
    if (n >= 1) {
      numerator +=
          (static_cast<Real>(n - 1) + b_value) *
          full_moments[static_cast<std::size_t>(n - 1)];
    }
    if (n >= 2) {
      numerator +=
          (static_cast<Real>(n - 2) + c_value) *
          full_moments[static_cast<std::size_t>(n - 2)];
    }
    full_moments[static_cast<std::size_t>(n + 1)] =
        numerator / static_cast<Real>(n + 1);
  }
  std::vector<Real> even_moments(static_cast<std::size_t>(degree / 2) + 1);
  for (int i = 0; i <= degree / 2; ++i) {
    even_moments[static_cast<std::size_t>(i)] =
        full_moments[static_cast<std::size_t>(2 * i)];
  }
  return even_moments;
}

Real BisectDerivativeMinimum(const std::vector<Real>& coefficients,
                             Real alpha, Real left, Real right, Real left_d) {
  if (!(left_d < 0)) {
    return left;
  }
  for (int iteration = 0; iteration < 96; ++iteration) {
    const Real middle = (left + right) / 2;
    const Real middle_d = EvaluateDerivative(coefficients, alpha, middle);
    if (middle_d < 0) {
      left = middle;
    } else {
      right = middle;
    }
  }
  return (left + right) / 2;
}

HighReal EvaluatePolynomialMP(const std::vector<Real>& coefficients,
                              Real alpha, Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  return HighDot(coefficients, EvenBasisMP(u, alpha, degree));
}

HighReal EvaluateDerivativeMP(const std::vector<Real>& coefficients,
                              Real alpha, Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  return HighDot(coefficients, EvenDerivativeBasisMP(u, alpha, degree));
}

Real RelativeSlackMP(const std::vector<Real>& coefficients, Real alpha,
                     Real u) {
  const int degree = 2 * static_cast<int>(coefficients.size() - 1);
  const auto values = EvenBasisMP(u, alpha, degree);
  const HighReal norm = HighRowNorm(values);
  if (!(norm > 0)) {
    return std::numeric_limits<Real>::infinity();
  }
  return (HighDot(coefficients, values) / norm).convert_to<Real>();
}

Real BisectDerivativeMinimumMP(const std::vector<Real>& coefficients,
                               Real alpha, Real left, Real right,
                               Real left_d) {
  if (!(left_d < 0)) {
    return left;
  }
  for (int iteration = 0; iteration < 150; ++iteration) {
    const Real middle = (left + right) / 2;
    const Real middle_d = EvaluateDerivativeMP(coefficients, alpha, middle)
                              .convert_to<Real>();
    if (middle_d < 0) {
      left = middle;
    } else {
      right = middle;
    }
  }
  return (left + right) / 2;
}

ScanResult ScanRayMP(const std::vector<Real>& coefficients, Real alpha,
                     Real u0, Real umax, int node_count, int threads) {
  const auto nodes = MakeNodes(u0, umax, node_count, 0);
  std::vector<HighReal> polynomial(nodes.size());
  std::vector<Real> derivative(nodes.size());

#pragma omp parallel for num_threads(threads)
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    polynomial[i] = EvaluatePolynomialMP(coefficients, alpha, nodes[i]);
    derivative[i] =
        EvaluateDerivativeMP(coefficients, alpha, nodes[i])
            .convert_to<Real>();
  }

  const int intervals = static_cast<int>(nodes.size()) - 1;
  std::vector<Real> minima(intervals, 0);
  std::vector<HighReal> minimum_values(intervals);
  std::vector<unsigned char> is_minimum(intervals, 0);

#pragma omp parallel for num_threads(threads)
  for (int i = 0; i < intervals; ++i) {
    const Real left_d = derivative[static_cast<std::size_t>(i)];
    const Real right_d = derivative[static_cast<std::size_t>(i + 1)];
    if (left_d < 0 && right_d >= 0) {
      const Real minimum = BisectDerivativeMinimumMP(
          coefficients, alpha, nodes[static_cast<std::size_t>(i)],
          nodes[static_cast<std::size_t>(i + 1)], left_d);
      minima[static_cast<std::size_t>(i)] = minimum;
      minimum_values[static_cast<std::size_t>(i)] =
          EvaluatePolynomialMP(coefficients, alpha, minimum);
      is_minimum[static_cast<std::size_t>(i)] = 1;
    }
  }

  ScanResult result;
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    const Real value = polynomial[i].convert_to<Real>();
    const Real slack = RelativeSlackMP(coefficients, alpha, nodes[i]);
    if (value < result.min_p) {
      result.min_p = value;
      result.min_u = nodes[i];
    }
    result.min_relative_slack = std::min(result.min_relative_slack, slack);
    if (slack < -1e-11L) {
      result.negative_nodes.push_back(nodes[i]);
    }
    if (is_minimum[i]) {
      const Real minimum = minima[i];
      const Real value_at_minimum =
          minimum_values[i].convert_to<Real>();
      const Real relative_slack =
          RelativeSlackMP(coefficients, alpha, minimum);
      result.minima.push_back(minimum);
      result.minimum_values.push_back(value_at_minimum);
      result.relative_slacks.push_back(relative_slack);
      if (value_at_minimum < result.min_p) {
        result.min_p = value_at_minimum;
        result.min_u = minimum;
      }
      result.min_relative_slack =
          std::min(result.min_relative_slack, relative_slack);
    }
  }
  return result;
}

ScanResult ScanRay(const std::vector<Real>& coefficients, Real alpha, Real u0,
                   Real umax, int node_count, int threads) {
  const auto nodes = MakeNodes(u0, umax, node_count, 0);
  std::vector<Real> polynomial(nodes.size());
  std::vector<Real> derivative(nodes.size());

#pragma omp parallel for num_threads(threads)
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    const auto [p, d] =
        EvaluatePolynomialAndDerivative(coefficients, alpha, nodes[i]);
    polynomial[i] = p;
    derivative[i] = d;
  }

  const int intervals = static_cast<int>(nodes.size()) - 1;
  std::vector<Real> minima(intervals, 0);
  std::vector<Real> minimum_values(intervals, 0);
  std::vector<unsigned char> is_minimum(intervals, 0);

#pragma omp parallel for num_threads(threads)
  for (int i = 0; i < intervals; ++i) {
    const Real left_d = derivative[static_cast<std::size_t>(i)];
    const Real right_d = derivative[static_cast<std::size_t>(i + 1)];
    if (left_d < 0 && right_d >= 0) {
      const Real minimum = BisectDerivativeMinimum(
          coefficients, alpha, nodes[static_cast<std::size_t>(i)],
          nodes[static_cast<std::size_t>(i + 1)], left_d);
      minima[static_cast<std::size_t>(i)] = minimum;
      minimum_values[static_cast<std::size_t>(i)] =
          EvaluatePolynomial(coefficients, alpha, minimum);
      is_minimum[static_cast<std::size_t>(i)] = 1;
    }
  }

  ScanResult result;
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    const Real slack = RelativeSlack(coefficients, alpha, nodes[i]);
    if (polynomial[i] < result.min_p) {
      result.min_p = polynomial[i];
      result.min_u = nodes[i];
    }
    result.min_relative_slack = std::min(result.min_relative_slack, slack);
    if (slack < -1e-11L) {
      result.negative_nodes.push_back(nodes[i]);
    }
    if (is_minimum[i]) {
      const Real minimum = minima[i];
      const Real value = minimum_values[i];
      const Real relative_slack =
          RelativeSlack(coefficients, alpha, minimum);
      result.minima.push_back(minimum);
      result.minimum_values.push_back(value);
      result.relative_slacks.push_back(relative_slack);
      if (value < result.min_p) {
        result.min_p = value;
        result.min_u = minimum;
      }
      result.min_relative_slack =
          std::min(result.min_relative_slack, relative_slack);
    }
  }
  return result;
}

struct LpSolution {
  int simplex_status = -1;
  int status = GLP_UNDEF;
  bool optimal = false;
  Real objective = -std::numeric_limits<Real>::infinity();
  Real zero_activity = 0;
  Real normalization_activity = 0;
  Real top_coefficient = 0;
  std::vector<Real> coefficients;
  std::vector<Real> active_cuts;
  bool origin_active = false;
  bool top_bound_active = false;
  bool margin_bound_active = false;
};

bool IsOptimalStatus(int status) {
  return status == GLP_OPT;
}

LpSolution SolveLp(const Options& options, Real alpha, Real u0,
                   const std::vector<Real>& cut_nodes,
                   const std::vector<HighReal>& normalization) {
  glp_term_out(GLP_OFF);
  glp_prob* lp = glp_create_prob();
  if (lp == nullptr) {
    throw std::runtime_error("glp_create_prob failed");
  }
  const int coefficient_count = options.degree / 2 + 1;
  const int column_count = coefficient_count + 1;
  const int positivity_rows = static_cast<int>(cut_nodes.size());
  const int zero_row = 1;
  const int normalization_row = 2;
  const int first_positivity_row = 3;
  const int row_count = positivity_rows + 2;

  glp_set_obj_dir(lp, GLP_MAX);
  glp_add_rows(lp, row_count);
  glp_add_cols(lp, column_count);

  glp_set_row_name(lp, zero_row, "strict_origin");
  glp_set_row_bnds(lp, zero_row, GLP_LO, 0, 0);
  glp_set_row_name(lp, normalization_row, "tail_normalization");
  glp_set_row_bnds(lp, normalization_row, GLP_FX, 0, 0);
  for (int i = 0; i < positivity_rows; ++i) {
    const int row = first_positivity_row + i;
    glp_set_row_name(lp, row, "cut");
    glp_set_row_bnds(lp, row, GLP_LO, 0, 0);
  }

  for (int j = 0; j < coefficient_count; ++j) {
    std::ostringstream name;
    name << "c_" << j;
    glp_set_col_name(lp, j + 1, name.str().c_str());
    glp_set_col_bnds(lp, j + 1, GLP_FR, 0, 0);
  }
  glp_set_col_name(lp, column_count, "relative_margin");
  glp_set_col_bnds(lp, column_count, GLP_DB, 0, 1);
  glp_set_obj_coef(lp, column_count, 1);
  glp_set_col_bnds(lp, coefficient_count, GLP_LO, options.top_floor, 0);

  const std::size_t maximum_entries =
      static_cast<std::size_t>(row_count) * column_count + 1;
  std::vector<int> row_index(maximum_entries);
  std::vector<int> column_index(maximum_entries);
  std::vector<double> value(maximum_entries);
  int entry = 0;
  const auto add_entry = [&](int row, int column, Real coefficient) {
    ++entry;
    row_index[static_cast<std::size_t>(entry)] = row;
    column_index[static_cast<std::size_t>(entry)] = column;
    value[static_cast<std::size_t>(entry)] =
        static_cast<double>(coefficient);
  };

  const auto zero_values = EvenBasisMP(0, alpha, options.degree);
  const HighReal zero_scale = HighRowNorm(zero_values);
  if (!(zero_scale > 0)) {
    glp_delete_prob(lp);
    throw std::runtime_error("zero row norm");
  }
  for (int j = 0; j < coefficient_count; ++j) {
    add_entry(
        zero_row, j + 1,
        (-zero_values[static_cast<std::size_t>(j)] / zero_scale)
            .convert_to<Real>());
  }
  add_entry(zero_row, column_count, -1);
  glp_set_row_bnds(lp, zero_row, GLP_LO, options.zero_margin, 0);

  const HighReal moment_scale = HighRowNorm(normalization);
  if (!(moment_scale > 0)) {
    glp_delete_prob(lp);
    throw std::runtime_error("normalization row norm");
  }
  for (int j = 0; j < coefficient_count; ++j) {
    add_entry(
        normalization_row, j + 1,
        (normalization[static_cast<std::size_t>(j)] / moment_scale)
            .convert_to<Real>());
  }
  const Real normalized_rhs =
      (HighReal(1) / moment_scale).convert_to<Real>();
  glp_set_row_bnds(lp, normalization_row, GLP_FX, normalized_rhs,
                   normalized_rhs);

  for (int i = 0; i < positivity_rows; ++i) {
    const int row = first_positivity_row + i;
    const auto basis_values =
        EvenBasisMP(cut_nodes[static_cast<std::size_t>(i)], alpha,
                    options.degree);
    const HighReal scale = HighRowNorm(basis_values);
    if (!(scale > 0)) {
      glp_delete_prob(lp);
      throw std::runtime_error("cut row norm");
    }
    for (int j = 0; j < coefficient_count; ++j) {
      add_entry(
          row, j + 1,
          (basis_values[static_cast<std::size_t>(j)] / scale)
              .convert_to<Real>());
    }
    add_entry(row, column_count, -1);
  }

  glp_load_matrix(lp, entry, row_index.data(), column_index.data(),
                  value.data());
  if (options.scale) {
    glp_scale_prob(lp, GLP_SF_AUTO);
  }

  glp_smcp simplex_parameters;
  glp_init_smcp(&simplex_parameters);
  simplex_parameters.msg_lev = GLP_MSG_OFF;
  simplex_parameters.meth =
      options.method == 2
          ? GLP_PRIMAL
          : (options.method == 1 ? GLP_DUAL : GLP_DUALP);
  simplex_parameters.presolve = options.presolve ? GLP_ON : GLP_OFF;
  simplex_parameters.tol_bnd = 1e-10;
  simplex_parameters.tol_dj = 1e-10;
  simplex_parameters.tol_piv = 1e-9;
  simplex_parameters.obj_ll = -1e20;
  simplex_parameters.obj_ul = 1e20;

  const int simplex_status = glp_simplex(lp, &simplex_parameters);
  LpSolution solution;
  solution.simplex_status = simplex_status;
  solution.status = glp_get_status(lp);
  solution.optimal =
      simplex_status == 0 && IsOptimalStatus(solution.status);
  if (solution.optimal) {
    solution.objective = glp_get_obj_val(lp);
    solution.zero_activity = glp_get_row_prim(lp, zero_row);
    solution.normalization_activity =
        glp_get_row_prim(lp, normalization_row);
    solution.coefficients.resize(static_cast<std::size_t>(coefficient_count));
    for (int j = 0; j < coefficient_count; ++j) {
      solution.coefficients[static_cast<std::size_t>(j)] =
          glp_get_col_prim(lp, j + 1);
    }
    solution.top_coefficient =
        solution.coefficients[static_cast<std::size_t>(coefficient_count - 1)];
    solution.origin_active =
        glp_get_row_stat(lp, zero_row) == GLP_NL ||
        std::fabs(solution.zero_activity - options.zero_margin) < 1e-8L;
    for (int i = 0; i < positivity_rows; ++i) {
      const int row = first_positivity_row + i;
      if (glp_get_row_stat(lp, row) == GLP_NL ||
          std::fabs(glp_get_row_prim(lp, row)) < 1e-8) {
        solution.active_cuts.push_back(
            cut_nodes[static_cast<std::size_t>(i)]);
      }
    }
    solution.top_bound_active =
        glp_get_col_stat(lp, coefficient_count) == GLP_NL ||
        std::fabs(solution.top_coefficient - options.top_floor) < 1e-8L;
    solution.margin_bound_active =
        glp_get_col_stat(lp, column_count) == GLP_NU ||
        std::fabs(glp_get_col_prim(lp, column_count) - 1) < 1e-8L;
  }
  glp_delete_prob(lp);
  return solution;
}

std::string LpStatusName(int status) {
  switch (status) {
    case GLP_OPT:
      return "optimal";
    case GLP_FEAS:
      return "feasible";
    case GLP_INFEAS:
      return "infeasible";
    case GLP_NOFEAS:
      return "no_feasible";
    case GLP_UNBND:
      return "unbounded";
    case GLP_UNDEF:
      return "undefined";
    default:
      return "unknown";
  }
}

bool ApproximatelyEqual(Real a, Real b, Real relative_tolerance) {
  return std::fabs(a - b) <=
         relative_tolerance * std::max<Real>({1, std::fabs(a), std::fabs(b)});
}

std::vector<Real> ClusterLocations(const std::vector<Real>& locations,
                                   Real tolerance) {
  if (locations.empty()) {
    return {};
  }
  std::vector<Real> sorted = locations;
  std::sort(sorted.begin(), sorted.end());
  std::vector<Real> result;
  std::vector<Real> cluster;
  for (const Real location : sorted) {
    if (!cluster.empty() &&
        !ApproximatelyEqual(cluster.back(), location, tolerance)) {
      Real sum = 0;
      for (const Real x : cluster) {
        sum += x;
      }
      result.push_back(sum / static_cast<Real>(cluster.size()));
      cluster.clear();
    }
    cluster.push_back(location);
  }
  Real sum = 0;
  for (const Real x : cluster) {
    sum += x;
  }
  result.push_back(sum / static_cast<Real>(cluster.size()));
  return result;
}

void AddUniqueCuts(std::vector<Real>& cuts, const std::vector<Real>& new_cuts,
                   Real tolerance) {
  for (const Real candidate : new_cuts) {
    bool duplicate = false;
    for (const Real existing : cuts) {
      if (std::fabs(candidate - existing) <=
          tolerance * std::max<Real>(1, std::fabs(candidate))) {
        duplicate = true;
        break;
      }
    }
    if (!duplicate) {
      cuts.push_back(candidate);
    }
  }
  std::sort(cuts.begin(), cuts.end());
}

std::string FormatReal(Real value) {
  std::ostringstream stream;
  stream << std::setprecision(30) << value;
  return stream.str();
}

void WriteCandidate(const Options& options, Real alpha, Real u0, Real umax,
                    const Candidate& candidate) {
  std::ofstream output(options.output_path);
  if (!output) {
    throw std::runtime_error("cannot open output path " +
                             options.output_path);
  }
  output << "{\n";
  output << "  \"schema\": \"adaptive_exchange_candidate_v1\",\n";
  output << "  \"dimension\": " << options.dimension << ",\n";
  output << "  \"alpha\": " << FormatReal(alpha) << ",\n";
  output << "  \"degree\": " << options.degree << ",\n";
  output << "  \"target_rho\": " << FormatReal(options.target_rho) << ",\n";
  output << "  \"target_t_cutoff_decimal\": ";
  if (options.dimension == 2) {
    output << "\"" << FormatReal(2 * u0) << "\",\n";
  } else {
    output << "null,\n";
  }
  output << "  \"basis_u_cutoff_decimal\": " << FormatReal(u0) << ",\n";
  output << "  \"t_cutoff_decimal\": ";
  if (options.dimension == 2) {
    output << "\"" << FormatReal(2 * u0) << "\",\n";
  } else {
    output << "null,\n";
  }
  output << "  \"u0_decimal\": " << FormatReal(u0) << ",\n";
  output << "  \"umax_decimal\": " << FormatReal(umax) << ",\n";
  output << "  \"zero_margin_decimal\": "
         << FormatReal(options.zero_margin) << ",\n";
  output << "  \"top_floor_decimal\": "
         << FormatReal(options.top_floor) << ",\n";
  output << "  \"normalization\": \""
         << (options.normalize_at_point ? "point_u0_plus_half"
                                        : "tail_integral")
         << "\",\n";
  output << "  \"lp_margin\": " << FormatReal(candidate.margin) << ",\n";
  output << "  \"lp_optimal\": " << (candidate.lp_optimal ? "true" : "false")
         << ",\n";
  output << "  \"exchange_rounds\": " << candidate.exchange_rounds << ",\n";
  output << "  \"cut_count\": " << candidate.cut_count << ",\n";
  output << "  \"p0_decimal\": " << FormatReal(candidate.p0) << ",\n";
  output << "  \"tail_integral_decimal\": " << FormatReal(candidate.integral)
         << ",\n";
  output << "  \"coeff_decimal\": [";
  for (std::size_t i = 0; i < candidate.coefficients.size(); ++i) {
    if (i != 0) {
      output << ", ";
    }
    output << "\"" << FormatReal(candidate.coefficients[i]) << "\"";
  }
  output << "],\n";
  output << "  \"contact_decimal\": [";
  for (std::size_t i = 0; i < candidate.contacts.size(); ++i) {
    if (i != 0) {
      output << ", ";
    }
    output << "\"" << FormatReal(candidate.contacts[i]) << "\"";
  }
  output << "],\n";
  output << "  \"contact_relative_slack\": [";
  for (std::size_t i = 0; i < candidate.contact_slacks.size(); ++i) {
    if (i != 0) {
      output << ", ";
    }
    output << "\"" << FormatReal(candidate.contact_slacks[i]) << "\"";
  }
  output << "],\n";
  output << "  \"active_cuts_decimal\": [";
  for (std::size_t i = 0; i < candidate.active_cuts.size(); ++i) {
    if (i != 0) {
      output << ", ";
    }
    output << "\"" << FormatReal(candidate.active_cuts[i]) << "\"";
  }
  output << "],\n";
  output << "  \"active_constraints\": {\n";
  output << "    \"origin\": "
         << (candidate.origin_active ? "true" : "false") << ",\n";
  output << "    \"top_bound\": "
         << (candidate.top_bound_active ? "true" : "false") << ",\n";
  output << "    \"margin_bound\": "
         << (candidate.margin_bound_active ? "true" : "false") << "\n";
  output << "  }\n";
  output << "}\n";
}

Candidate Search(const Options& options, Real alpha, Real u0, Real umax) {
  const auto moments = TailMoments(u0, alpha, options.degree);
  std::vector<HighReal> normalization;
  if (options.normalize_at_point) {
    normalization =
        EvenBasisMP(u0 + 0.5L, alpha, options.degree);
  } else {
    normalization.reserve(moments.size());
    for (const Real value : moments) {
      normalization.emplace_back(value);
    }
  }
  auto base_nodes =
      MakeNodes(u0, umax, options.base_nodes, options.start);
  std::vector<Real> cuts = base_nodes;
  Candidate candidate;
  candidate.u0 = u0;
  candidate.umax = umax;

  for (int round = 0; round < options.max_exchange_rounds; ++round) {
    const LpSolution solution =
        SolveLp(options, alpha, u0, cuts, normalization);
    if (!solution.optimal) {
      std::cerr << "LP stopped at round " << round << ": simplex_status="
                << solution.simplex_status
                << " status=" << LpStatusName(solution.status) << "\n";
      candidate.exchange_rounds = round;
      candidate.cut_count = static_cast<int>(cuts.size());
      candidate.margin = solution.objective;
      return candidate;
    }
    candidate.lp_optimal = true;
    candidate.margin = solution.objective;
    candidate.coefficients = solution.coefficients;
    candidate.active_cuts = solution.active_cuts;
    candidate.origin_active = solution.origin_active;
    candidate.top_bound_active = solution.top_bound_active;
    candidate.margin_bound_active = solution.margin_bound_active;
    candidate.exchange_rounds = round + 1;
    candidate.cut_count = static_cast<int>(cuts.size());
    std::cerr << "round " << round + 1
              << ": zero_activity=" << static_cast<double>(
                     solution.zero_activity)
              << " normalization_activity="
              << static_cast<double>(solution.normalization_activity)
              << " top=" << static_cast<double>(solution.top_coefficient)
              << "\n";

    const ScanResult scan =
        options.mp_scan
            ? ScanRayMP(solution.coefficients, alpha, u0, umax,
                        options.scan_nodes, options.threads)
            : ScanRay(solution.coefficients, alpha, u0, umax,
                      options.scan_nodes, options.threads);
    std::vector<Real> minimum_locations;
    for (std::size_t i = 0; i < scan.minima.size(); ++i) {
      if (scan.relative_slacks[i] < -1e-11L) {
        minimum_locations.push_back(scan.minima[i]);
      }
    }
    int sampled_budget = std::max(
        1, options.max_new_cuts - static_cast<int>(minimum_locations.size()));
    std::vector<Real> negative_locations = minimum_locations;
    if (!scan.negative_nodes.empty() && sampled_budget > 0) {
      const int negative_count =
          static_cast<int>(scan.negative_nodes.size());
      const int stride =
          std::max(1, (negative_count + sampled_budget - 1) / sampled_budget);
      for (int i = 0; i < negative_count; i += stride) {
        negative_locations.push_back(
            scan.negative_nodes[static_cast<std::size_t>(i)]);
      }
      negative_locations.push_back(scan.negative_nodes.back());
    }
    if (scan.min_p < 0 && negative_locations.empty()) {
      negative_locations.push_back(scan.min_u);
    }
    if (negative_locations.empty()) {
      candidate.contacts =
          ClusterLocations(scan.minima, static_cast<Real>(1e-7));
      candidate.contact_slacks.clear();
      candidate.contact_slacks.reserve(candidate.contacts.size());
      for (const Real contact : candidate.contacts) {
        candidate.contact_slacks.push_back(
            RelativeSlack(solution.coefficients, alpha, contact));
      }
      break;
    }

    const std::size_t old_size = cuts.size();
    AddUniqueCuts(cuts, negative_locations, 1e-10L);
    if (cuts.size() == old_size) {
      std::cerr << "exchange stalled with unresolved negative scan\n";
      break;
    }
    std::cerr << "round " << round + 1 << ": margin "
              << static_cast<double>(solution.objective) << ", added "
              << cuts.size() - old_size << " cuts, total " << cuts.size()
              << "\n";
  }

  if (candidate.coefficients.empty()) {
    return candidate;
  }
  candidate.p0 =
      EvaluatePolynomialMP(candidate.coefficients, alpha, 0)
          .convert_to<Real>();
  candidate.integral = Dot(candidate.coefficients, moments);
  return candidate;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const Options options = ParseOptions(argc, argv);
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(options.threads);
#endif

    const Real alpha = static_cast<Real>(options.dimension) / 2 - 1;
    const Real pi = Pi();
    const Real u0 =
        options.target_t > 0
            ? options.target_t / 2
            : pi * options.target_rho * options.target_rho;
    const Real degree_scale =
        2 * (options.degree + 2) * (options.degree + 2);
    const Real umax =
        std::max<Real>({256, degree_scale + 64, u0 + 64, 24 * u0});

    Candidate candidate = Search(options, alpha, u0, umax);
    WriteCandidate(options, alpha, u0, umax, candidate);
    std::cout << "schema=adaptive_exchange_candidate_v1"
              << " dimension=" << options.dimension
              << " degree=" << options.degree
              << " rho=" << static_cast<double>(options.target_rho)
              << " u0=" << static_cast<double>(u0)
              << " lp_margin=" << static_cast<double>(candidate.margin)
              << " p0=" << static_cast<double>(candidate.p0)
              << " contacts=" << candidate.contacts.size()
              << " rounds=" << candidate.exchange_rounds << "\n";
    if (!candidate.lp_optimal) {
      return 2;
    }
    if (candidate.contacts.empty()) {
      std::cerr << "warning: no reportable contacts\n";
    }
    if (!(candidate.p0 < 0)) {
      std::cerr << "warning: LP candidate does not have strict P(0)<0\n";
      return 3;
    }
    if (!(candidate.margin > 0)) {
      std::cerr << "warning: LP candidate has no positive relative margin\n";
      return 4;
    }
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "adaptive_exchange: " << error.what() << "\n";
    return 1;
  }
}
