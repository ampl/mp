
#include "mp/easy-modeler.h"

#include "converter-flat-test.h"

namespace {

using InterfaceTester_MaxConstraint =
             InterfaceTesterWithBackendAcceptingConstraints<mp::MaxConstraint>;

TEST_F(InterfaceTester_MaxConstraint, AcceptanceQueriesKeepVirtualAndDirectResults) {
  const auto& keeper = GetInterface().GetFlatCvt().GetConstraintKeeper(
      (const mp::MaxConstraint*)nullptr);
  const mp::BasicConstraintKeeper& base = keeper;
  const auto& api = GetBackend();
  EXPECT_EQ(mp::ConstraintAcceptanceLevel::Recommended,
            keeper.GetModelAPIAcceptance());
  EXPECT_EQ(keeper.GetModelAPIAcceptance(), base.GetModelAPIAcceptance(api));
  EXPECT_EQ(mp::ExpressionAcceptanceLevel::NotAccepted,
            keeper.GetModelAPIAcceptanceEXPR());
  EXPECT_EQ(keeper.GetModelAPIAcceptanceEXPR(), base.GetModelAPIAcceptanceEXPR(api));
}

TEST_F(InterfaceTester_MaxConstraint, MaximumConstraintIsPassedToBackend) {
  auto con=GetModel().AddCon(5.0, 5.0);
  const auto args = GetInterface().AddVars(3, -1.0, 11.0);
  con.set_nonlinear_expr(MakeIterated(GetModel(), mp::expr::MAX, args ));
  GetInterface().ConvertModel();
  ASSERT_HAS_CONSTRAINT( GetBackend(), mp::MaxConstraint(3, args) );
}

/// A repeated solve (e.g., a second AMPLSSolve()) starts the solve
/// iterations again; before, the second run did not solve at all.
TEST_F(InterfaceTester_MaxConstraint, RepeatedSolveRunsAgain) {
  GetInterface().AddVars(1, 0.0, 1.0);
  GetInterface().ConvertModel();
  auto stt = []() { return mp::sol::SOLVED; };
  auto sol = []() { return mp::Solution{}; };
  auto& itf = GetInterface();
  itf.StartSolveIterations();
  EXPECT_TRUE(itf.PrepareSolveIteration(stt, sol));
  EXPECT_FALSE(itf.PrepareSolveIteration(stt, sol));
  itf.StartSolveIterations();                  // the second solve
  EXPECT_TRUE(itf.PrepareSolveIteration(stt, sol));
  EXPECT_FALSE(itf.PrepareSolveIteration(stt, sol));
}


/// By default (cvt:pre:inteps and cvt:pre:ulps 0), bounds of integer
/// variables are not rounded at all, as in release 20261029 and before: the solver
/// applies its integrality tolerance. Exact rounding would cut off
/// 168000007 from the computed bound 168000006.99999997.
/// With the options, they are rounded inwards within
/// max(cvt:pre:inteps, cvt:pre:ulps ulp(b)): rounding errors of computed
/// bounds are removed, real fractional parts are kept.
TEST_F(InterfaceTester_MaxConstraint, RoundIntBoundUsesUlpTolerance) {
  auto& m = GetInterface().GetFlatCvt().GetModel();
  const int v = m.AddVar__basic(-1e10, 1e10, mp::var::INTEGER);
  const double b = 16800000.7 / 0.1;           // 168000006.99999997
  ASSERT_FALSE(m.tolerances().CanRoundToInteger());   // defaults
  EXPECT_EQ(b, m.RoundIntBound(v, b, true));
  EXPECT_EQ(b, m.RoundIntBound(v, b, false));
  EXPECT_EQ(3.0 + 5e-7, m.RoundIntBound(v, 3.0 + 5e-7, true));
  EXPECT_EQ(2.5, m.RoundIntBound(v, 2.5, false));
  m.tolerances().Set(1e-6, 16, 0.0);           // opt-in
  EXPECT_EQ(168000007.0, m.RoundIntBound(v, b, true));
  EXPECT_EQ(168000007.0, m.RoundIntBound(v, -(-b), false));
  EXPECT_EQ(-168000007.0, m.RoundIntBound(v, -b, false));
  // 1e9 + 5e-5 is far above rounding error: lb 1e9+1, ub 1e9
  EXPECT_EQ(1e9 + 1.0, m.RoundIntBound(v, 1e9 + 5e-5, true));
  EXPECT_EQ(1e9, m.RoundIntBound(v, 1e9 + 5e-5, false));
  EXPECT_EQ(600000000.0, m.RoundIntBound(v, 599999999.5, true));
  EXPECT_EQ(599999999.0, m.RoundIntBound(v, 599999999.5, false));
  // Small values: the absolute tolerance (cvt:pre:inteps=1e-6 set above)
  EXPECT_EQ(3.0, m.RoundIntBound(v, 3.0 + 1e-10, false));
  EXPECT_EQ(3.0, m.RoundIntBound(v, 3.0 - 1e-10, true));
  EXPECT_EQ(3.0, m.RoundIntBound(v, 3.0 + 5e-7, true));
  EXPECT_EQ(3.0, m.RoundIntBound(v, 3.0 - 5e-7, false));
  EXPECT_EQ(4.0, m.RoundIntBound(v, 3.0 + 1e-5, true));
  EXPECT_EQ(2.0, m.RoundIntBound(v, 3.0 - 1e-5, false));
  // An exact integer is returned as is, also where the tolerance (0.5)
  // is below the spacing of doubles: 2^52 + 1 -/+ 0.5 is not
  // representable and would be rounded to the even neighbour
  const double big = 4503599627370497.0;       // 2^52 + 1
  EXPECT_EQ(big, m.RoundIntBound(v, big, true));
  EXPECT_EQ(big, m.RoundIntBound(v, big, false));
  EXPECT_EQ(-big, m.RoundIntBound(v, -big, true));
  EXPECT_EQ(-big, m.RoundIntBound(v, -big, false));
}


/// Result bounds of floor/ceil/round/trunc: by default exact, as
/// in release 20261029 and before (floor of 3.9999999999999996 is 3). With
/// cvt:pre:ulps, a fractional argument bound is moved outward by the
/// floating-point margin, so that a rounding error in it does not
/// cut off a solution; never by a feasibility tolerance.
TEST_F(InterfaceTester_MaxConstraint, RoundBoundOutwardToleratesRoundingError) {
  auto& cvt = GetInterface().GetFlatCvt();
  auto floor = [](double v) { return std::floor(v); };
  auto ceil = [](double v) { return std::ceil(v); };
  auto round = [](double v) { return std::nearbyint(v); };
  const double ub4 = (2.0/3.0)*5 + (1.0/3.0)*2;   // 3.9999999999999996
  ASSERT_LT(ub4, 4.0);
  EXPECT_EQ(3.0, cvt.RoundBoundOutward(ub4, 1, floor));   // default
  cvt.GetModel().tolerances().Set(0.0, 16, 0.0);           // ulps=16
  EXPECT_EQ(4.0, cvt.RoundBoundOutward(ub4, 1, floor));
  const double lbm2 = std::nextafter(-2.0, 0.0);  // -1.9999999999999998
  ASSERT_GT(lbm2, -2.0);
  EXPECT_EQ(-2.0, cvt.RoundBoundOutward(lbm2, -1, ceil));
  EXPECT_EQ(4.0, cvt.RoundBoundOutward(3.4999999999999996, 1, round));
  // Exact integers are kept; real fractional parts still round
  EXPECT_EQ(3.0, cvt.RoundBoundOutward(3.0, -1, floor));
  EXPECT_EQ(3.0, cvt.RoundBoundOutward(3.0, 1, ceil));
  EXPECT_EQ(2.0, cvt.RoundBoundOutward(2.5, -1, floor));
  EXPECT_EQ(2.0, cvt.RoundBoundOutward(2.5, 1, floor));
  EXPECT_EQ(3.0, cvt.RoundBoundOutward(2.5, -1, ceil));
  // Data within 1e-6 of an integer (not a rounding error): floor(x) at
  // x <= 3.9999995 is at most 3
  EXPECT_EQ(3.0, cvt.RoundBoundOutward(3.9999995, 1, floor));
  EXPECT_EQ(1.0, cvt.RoundBoundOutward(0.0000005, -1, ceil));
}

/// Decision margin d = max(cvt:pre:cmptol, cvt:pre:ulps ulp), 0 by
/// default (exact decisions, as in release 20261029 and before). With the options,
/// a comparison is decided false from body bounds only if they miss
/// the right-hand side by more than d (one ulp is not enough)
TEST_F(InterfaceTester_MaxConstraint, DecisionMarginCoversRoundingError) {
  auto& cvt = GetInterface().GetFlatCvt();
  const double ub = std::nextafter(2.0, 0.0);  // (5+1)/3 computed in steps
  EXPECT_EQ(0.0, cvt.DecisionMargin(2.0));           // default: exact
  EXPECT_TRUE(ub < 2.0 - cvt.DecisionMargin(2.0));   // decided false
  cvt.GetModel().tolerances().Set(0.0, 16, 1e-6);    // opt-in
  EXPECT_FALSE(ub < 2.0 - cvt.DecisionMargin(2.0));
  EXPECT_TRUE(1.9 < 2.0 - cvt.DecisionMargin(2.0));
  EXPECT_EQ(1e-6, cvt.DecisionMargin(2.0));          // cvt:pre:cmptol
  mp::NumericTolerances exact;                       // cmptol=0
  exact.Set(-1.0, 16, 0.0);
  EXPECT_LT(2.0 - exact.DecisionMargin(2.0), ub);    // ub not below c-d
  EXPECT_LT(exact.DecisionMargin(2.0), 1e-13);
  exact.Set(-1.0, 0, 0.0);                           // cvt:pre:all=0
  EXPECT_EQ(0.0, exact.DecisionMargin(2.0));
}

/// Decisions of inequalities from body bounds [L, U]: non-strict ones
/// hold up to d; strict ones are FALSE as negations of the opposite
/// non-strict ones with the same d, but TRUE only exactly (margin m);
/// otherwise undecided (0)
TEST_F(InterfaceTester_MaxConstraint, DecideByBoundsSymmetric) {
  using Cvt = std::decay_t<decltype(GetInterface().GetFlatCvt())>;
  const double d = 1e-6, m = 1e-15;
  // body >= 4 at body in [0, 3.9999995] (h1): undecided
  EXPECT_EQ(0, Cvt::DecideByBounds<1>(0.0, 3.9999995, 4.0, d, m));
  EXPECT_EQ(-1, Cvt::DecideByBounds<1>(0.0, 3.9999995, 4.0, m, m));
  EXPECT_EQ(-1, Cvt::DecideByBounds<1>(0.0, 3.99, 4.0, d, m));
  EXPECT_EQ(1, Cvt::DecideByBounds<1>(3.9999995, 5.0, 4.0, d, m));
  // x > -5e-7 at x >= 0 holds exactly: TRUE (V1O-02)
  EXPECT_EQ(1, Cvt::DecideByBounds<2>(0.0, 1.0, -5e-7, d, m));
  EXPECT_EQ(1, Cvt::DecideByBounds<-2>(0.0, 1.0, 1.0000005, d, m));
  // ... but not within d only: undecided
  EXPECT_EQ(0, Cvt::DecideByBounds<2>(0.0, 1.0, 0.0, d, m));
  // body <= c and body > c are never both TRUE; le TRUE <=> gt FALSE
  for (double c: {2.9999995, 3.0, 3.0000005, 3.1, 2.9, -5e-7})
    for (double U: {3.0, 2.0, 4.0}) {
      const int le = Cvt::DecideByBounds<-1>(0.0, U, c, d, m);
      const int gt = Cvt::DecideByBounds<2>(0.0, U, c, d, m);
      EXPECT_EQ(le > 0, gt < 0) << "c=" << c << " U=" << U;
      EXPECT_FALSE(le > 0 && gt > 0) << "c=" << c << " U=" << U;
      EXPECT_TRUE(gt <= 0 || le <= 0);
    }
  // body >= c and body < c likewise
  for (double c: {2.9999995, 3.0, 3.0000005, 3.1, 2.9})
    for (double L: {3.0, 2.0, 4.0}) {
      const int ge = Cvt::DecideByBounds<1>(L, 6.0, c, d, m);
      const int lt = Cvt::DecideByBounds<-2>(L, 6.0, c, d, m);
      EXPECT_EQ(ge > 0, lt < 0) << "c=" << c << " L=" << L;
      EXPECT_FALSE(ge > 0 && lt > 0) << "c=" << c << " L=" << L;
    }
  // x > 6 at x <= 6: false (C1F-08)
  EXPECT_EQ(-1, Cvt::DecideByBounds<2>(0.0, 6.0, 6.0, d, m));
}

/// The floating-point margin comes from the compared constant only
/// (V1F-01); where it exceeds cvt:pre:cmptol, it is the decision
/// margin, as with cvt:pre:cmptol=0 (W1F-01, W1F-07)
TEST_F(InterfaceTester_MaxConstraint, DecisionMarginFromConstant) {
  mp::NumericTolerances t;
  EXPECT_EQ(0.0, t.DecisionMargin(0.001));       // defaults: exact
  EXPECT_EQ(0.0, t.DecisionMargin(1e12));
  t.Set(1e-6, 16, 1e-6);                         // 1e-6, 16 ulp
  EXPECT_EQ(1e-6, t.DecisionMargin(0.001));
  EXPECT_EQ(1e-6, t.DecisionMargin(5.0));
  EXPECT_EQ(t.FPMargin(1e12), t.DecisionMargin(1e12));  // 16 ulp, 2e-3
  EXPECT_GT(t.DecisionMargin(1e12), 1e-6);
  t.Set(-1.0, 16, 0.0);                          // cmptol=0: exact
  EXPECT_EQ(t.FPMargin(1e12), t.DecisionMargin(1e12));  // ... up to m
  EXPECT_LT(t.DecisionMargin(1e12), 3e-3);
}

/// A margin m above cvt:pre:cmptol decides with d = m: x >= 1000 at
/// x <= 10 with cvt:pre:cmptol=1e-12 (m = 1.8e-12) is false, and
/// x <= U at x <= U = 1e13 is true (W1F-01, W1F-07)
TEST_F(InterfaceTester_MaxConstraint, DecisionMarginAboveCmptol) {
  using Cvt = std::decay_t<decltype(GetInterface().GetFlatCvt())>;
  mp::NumericTolerances t;
  t.Set(1e-6, 16, 1e-12);                        // cvt:pre:cmptol=1e-12
  const double m = t.FPMargin(1000.0);
  ASSERT_GT(m, 1e-12);
  EXPECT_EQ(m, t.DecisionMargin(1000.0));
  EXPECT_EQ(-1, Cvt::DecideByBounds<1>(
              0.0, 10.0, 1000.0, t.DecisionMargin(1000.0), m));
  mp::NumericTolerances t0;
  t0.Set(1e-6, 16, 1e-6);                        // the options at 1e-6/16
  const double U = 1e13, d = t0.DecisionMargin(U), mU = t0.FPMargin(U);
  EXPECT_EQ(mU, d);
  EXPECT_EQ(1, Cvt::DecideByBounds<-1>(0.0, U, U, d, mU));    // x <= U
  EXPECT_EQ(-1, Cvt::DecideByBounds<2>(0.0, U, U, d, mU));    // x > U
}

/// Integrality of the model's constants: exact by default, as AMPL
/// evaluates them and as in release 20261029 and before (0.3/0.1 is not 3; users
/// round such data); within cvt:pre:inteps if positive. The ulps
/// margin never applies to constants, only to computed bounds.
TEST_F(InterfaceTester_MaxConstraint, NumericTolerancesIntegrality) {
  mp::NumericTolerances t;                       // defaults: all 0
  EXPECT_EQ(0.3/0.1, t.SnapToInteger(0.3/0.1));  // 2.9999999999999996
  EXPECT_EQ(3.0000005, t.SnapToInteger(3.0000005));
  EXPECT_TRUE(t.IsNearInteger(3.0));
  EXPECT_FALSE(t.IsNearInteger(3.0000001));
  EXPECT_FALSE(t.CanRoundToInteger());           // bounds as computed
  t.Set(1e-6, 0, 0.0);                           // cvt:pre:inteps=1e-6
  EXPECT_EQ(3.0, t.SnapToInteger(0.3/0.1));
  EXPECT_EQ(3.0, t.SnapToInteger(3.0000005));
  EXPECT_EQ(3.00001, t.SnapToInteger(3.00001));
  EXPECT_FALSE(t.IsNearInteger(2.5));
  t.Set(0.7, 16, 1e-6);                          // capped below 0.5
  EXPECT_FALSE(t.IsNearInteger(2.5));
  t.Set(-1.0, 16, 0.0);                          // ulps only:
  EXPECT_EQ(0.3/0.1, t.SnapToInteger(0.3/0.1));  // constants exact
  EXPECT_TRUE(t.CanRoundToInteger());            // bounds with margin
  EXPECT_GT(t.IntTol(0.3/0.1), 0.0);
  t.Set(-1.0, 0, 0.0);                           // cvt:pre:all=0
  EXPECT_EQ(0.3/0.1, t.SnapToInteger(0.3/0.1));
  EXPECT_FALSE(t.CanRoundToInteger());
}

/// The floating-point margin is at most 0.25 (MaxFPMargin()): 16 ulp
/// exceed 1 from 2^48, where a margin would move bounds and decisions
/// by whole integers (x == 2^49 decided true at x = 2^49 + 1)
TEST_F(InterfaceTester_MaxConstraint, FPMarginCappedForLargeValues) {
  mp::NumericTolerances t;
  EXPECT_EQ(0.0, t.FPMargin(std::ldexp(1.0, 49)));   // default: none
  t.Set(0.0, 16, 0.0);
  EXPECT_EQ(16 * mp::NumericTolerances::Ulp(3.0), t.FPMargin(3.0));
  EXPECT_GT(16 * mp::NumericTolerances::Ulp(std::ldexp(1.0, 49)), 1.0);
  EXPECT_EQ(0.25, t.FPMargin(std::ldexp(1.0, 49)));
  EXPECT_EQ(0.25, t.FPMargin(-1e15));
  EXPECT_EQ(0.25, t.DecisionMargin(1e15));
  EXPECT_LE(t.IntTol(1e15 + 0.5), 0.25);
  t.Set(0.0, 1000000, 0.0);                      // any ulps: still capped
  EXPECT_EQ(0.25, t.FPMargin(1e12));             // 1e6 ulp = 122
}

/// cvt:pre:ulpsmax (default 16): the margin up to which results are
/// checked for a warning; not checked when cvt:pre:ulps is not below it
TEST_F(InterfaceTester_MaxConstraint, UlpsMaxMargin) {
  mp::NumericTolerances t;
  EXPECT_TRUE(t.CheckUlpsMax());                 // ulps 0 < ulpsmax 16
  EXPECT_EQ(16 * mp::NumericTolerances::Ulp(2.0), t.FPMarginMax(2.0));
  EXPECT_EQ(0.0, t.FPMargin(2.0));               // results: exact
  EXPECT_EQ(0.25, t.FPMarginMax(1e15));          // capped
  t.SetUlpsMax(0);
  EXPECT_FALSE(t.CheckUlpsMax());
  t.SetUlpsMax(16);
  t.Set(0.0, 16, 0.0);                           // cvt:pre:ulps=16
  EXPECT_FALSE(t.CheckUlpsMax());
}

/// Shared constants (MakeFixedVar()) are continuous: never rounded,
/// also when equal to a fractional value near an integer
TEST_F(InterfaceTester_MaxConstraint, SharedConstantsNeverRounded) {
  auto& cvt = GetInterface().GetFlatCvt();
  cvt.GetModel().tolerances().Set(1e-6, 16, 0.0);   // rounding on
  const int c = int( cvt.MakeFixedVar(2.9999995) );
  auto& m = cvt.GetModel();
  EXPECT_EQ(mp::var::CONTINUOUS, m.var_type(c));
  EXPECT_FALSE(m.is_var_implied_int(c));
  EXPECT_EQ(2.9999995, m.RoundIntBound(c, 2.9999995, true));
  m.set_lb(c, 2.9999995);
  m.set_ub(c, 2.9999995);
  EXPECT_EQ(2.9999995, m.lb(c));
  EXPECT_EQ(2.9999995, m.ub(c));
}

/// cvt:uenc:maxdom: unary encoding only for domains up to 1e6 values
TEST_F(InterfaceTester_MaxConstraint, UEncMaxDomain) {
  const auto& cvt = GetInterface().GetFlatCvt();
  EXPECT_TRUE(cvt.IfDomainFitsUEnc(0.0, 999999.0));
  EXPECT_FALSE(cvt.IfDomainFitsUEnc(0.0, 1e6));
  // A one-hot sum 1633*b1 + ... + 1640*b8 has computed bounds
  // [0, 13092]: within the default, so such domains stay encoded
  EXPECT_TRUE(cvt.IfDomainFitsUEnc(0.0, 13092.0));
  EXPECT_FALSE(cvt.IfDomainFitsUEnc(-5e5, 5e5));
}

/// sol:chk:mode bits 32..512: a functional result is compared with its
/// recomputed value on the side its context requires
TEST(SolCheckTest, ContextSignedDifference) {
  using mp::Context;
  // count required >= 2 (positive context): solver's 2, true 3: fine
  EXPECT_LT(mp::ContextSignedDifference(2.0 - 3.0, Context::CTX_POS), 0.0);
  EXPECT_GT(mp::ContextSignedDifference(3.0 - 2.0, Context::CTX_POS), 0.0);
  // max used below an upper bound (negative context): solver's 1, true 0
  EXPECT_LT(mp::ContextSignedDifference(1.0 - 0.0, Context::CTX_NEG), 0.0);
  EXPECT_EQ(1.0, mp::ContextSignedDifference(-1.0, Context::CTX_MIX));
}


/// The check of a conditional comparison with the solver's values:
/// its truth within sol:chk:logtol; a differing result is a violation
/// of 1. With recomputed values and for strict kinds: exact (V1F-10)
TEST(SolCheckTest, ConditionalTruthWithinLogTol) {
  const std::vector<mp::var::Type> types(2, mp::var::CONTINUOUS);
  const std::vector<double> lb{0.0, 0.0}, ub{1.0, 1.0};
  auto viol = [&](auto&& con, double lt, bool recomp) {
    mp::VarInfoStatic x(1e-6, lt, recomp, {1e-4 - 1e-7, 1.0}, {},
                        types, lb, ub, 100, 100);
    return con.ComputeViolation(x).viol_;
  };
  mp::CondLinConGE ge { 1, { { {1.0}, {0} }, 1e-4 } };   // b <==> x >= c
  ge.SetContext(mp::Context::CTX_POS);
  EXPECT_EQ(0.0, viol(ge, 1e-5, false));      // holds within logtol
  EXPECT_EQ(1.0, viol(ge, 0.0, false));       // exactly false, b = 1
  EXPECT_GT(1e-6, viol(ge, 1e-5, true));      // recomputed: exact gap
  mp::CondLinConGT gt { 1, { { {1.0}, {0} }, 1e-4 - 2e-7 } };
  gt.SetContext(mp::Context::CTX_POS);
  EXPECT_EQ(0.0, viol(gt, 0.0, false));       // strict: exact, holds
}

/// The truth band of sol:chk:logtol is symmetric: b = 0 is wrong only if
/// the comparison holds by more than logtol (b <==> x >= c, with
/// x = c - cvt:mip:eps as a MIP solver returns for b = 0), and a wrong
/// result is an absolute violation, also for a large constant c
TEST(SolCheckTest, ConditionalTruthBand__symmetric_absolute) {
  const std::vector<mp::var::Type> types(2, mp::var::CONTINUOUS);
  const std::vector<double> lb{0.0, 0.0}, ub{1e9, 1.0};
  auto viol = [&](mp::CondLinConGE con, mp::Context ctx,   // x, b
                  double x, double b, double lt, bool recomp) {
    mp::VarInfoStatic xi(1e-6, lt, recomp, {x, b}, {},
                         types, lb, ub, 100, 100);
    con.SetContext(ctx);
    return con.ComputeViolation(xi);
  };
  const auto MIX = mp::Context::CTX_MIX, POS = mp::Context::CTX_POS,
      NEG = mp::Context::CTX_NEG;
  mp::CondLinConGE ge { 1, { { {1.0}, {0} }, 5.0 } };   // b <==> x >= 5
  // b = 0 at x = 5 - 1e-7 (cvt:mip:eps=1e-7): correct, any logtol
  EXPECT_EQ(0.0, viol(ge, MIX, 5 - 1e-7, 0, 1e-6, false).viol_);
  EXPECT_EQ(0.0, viol(ge, NEG, 5 - 1e-7, 0, 1e-6, false).viol_);
  EXPECT_EQ(0.0, viol(ge, MIX, 5 - 1e-7, 0, 0.0, false).viol_);
  // b = 0 at x = 5: within logtol accepted; exact (logtol 0) wrong
  EXPECT_EQ(0.0, viol(ge, MIX, 5, 0, 1e-6, false).viol_);
  EXPECT_EQ(1.0, viol(ge, MIX, 5, 0, 0.0, false).viol_);
  // b = 0 clearly wrong
  EXPECT_EQ(1.0, viol(ge, MIX, 6, 0, 1e-6, false).viol_);
  EXPECT_EQ(1.0, viol(ge, NEG, 6, 0, 1e-6, false).viol_);
  // b = 1 within logtol below c: accepted
  EXPECT_EQ(0.0, viol(ge, POS, 5 - 1e-7, 1, 1e-6, false).viol_);
  // Large constant: b = 1 at x = 2e6 < 2.4e6 is reported
  // (before, the relative check against c hid it)
  mp::CondLinConGE big { 1, { { {1.0}, {0} }, 2.4e6 } };
  const auto v = viol(big, POS, 2e6, 1, 1e-6, false);
  EXPECT_TRUE(v.Check(1e-6, 1e-6).first);
  // Recomputed values: the exact gap, as before
  EXPECT_EQ(4e5, viol(big, POS, 2e6, 1, 1e-6, true).viol_);
}


/////////////////////////////// Quadratics //////////////////////////////////
///
/// Probably this tests more the Problem Flattener,
/// or the whole chain up to ModelAPI
using InterfaceTester_QuadraticConstraint =
             InterfaceTesterWithBackendAcceptingConstraints<mp::QuadConRange>;

/// EasyModeler syntax
TEST_F(InterfaceTester_QuadraticConstraint, QuadExprIsMultipliedOutAndInlined) {
  auto modeler = mp::MakeEasyModeler(GetModel());
  auto x = modeler.AddVars(3, -1.0, 11.0);
  modeler.AddAlgCon(5.0,
                    (5*x[0]+3) * (6*x[1]+2) + x[2],
                    INFINITY);
  GetInterface().ConvertModel();
  const auto xi = modeler.GetVarIndices(x);
  auto lt = mp::LinTerms{ {10.0, 18.0, 1.0}, {xi[0], xi[1], xi[2]} };
  auto qt = mp::QuadTerms{ {30.0}, {xi[0]}, {xi[1]} };
  ASSERT_HAS_CONSTRAINT( GetBackend(), mp::QuadConRange(
    { std::move(lt), std::move(qt) },
    {-1.0, INFINITY} ) );
}

TEST_F(InterfaceTester_QuadraticConstraint, Pow2_isMultipliedOutAndInlined) {
  auto modeler = mp::MakeEasyModeler(GetModel());
  auto x = modeler.AddVars(3, -1.0, 11.0);
  modeler.AddAlgCon(5.0,
                    ((8*x[0] + 2*x[1] + 3)^2)            // C++ operator precedence
                      + 3.5*x[2],
                    INFINITY);
  GetInterface().ConvertModel();
  const auto xi = modeler.GetVarIndices(x);
  auto lt = mp::LinTerms{ {48, 12, 3.5}, {xi[0], xi[1], xi[2]} };
  auto qt = mp::QuadTerms{ {64, 4, 32}, {xi[0], xi[1], xi[0]}, {xi[0], xi[1], xi[1]} };
  ASSERT_HAS_CONSTRAINT( GetBackend(), mp::QuadConRange(
    { std::move(lt), std::move(qt) },
    {-4.0, INFINITY} ) );
}


TEST_F(InterfaceTester_QuadraticConstraint, QuadConstraintIsPassedToBackend__OldSyntax) {
  auto con=GetModel().AddCon(5.0, 5.0);
  const auto args = GetInterface().AddVars(2, -1.0, 11.0);
  con.set_nonlinear_expr(GetModel().MakeBinary(mp::expr::MUL,
                                               GetModel().MakeVariable( args[0] ),
                                               GetModel().MakeVariable( args[1] ) ) );
  GetInterface().ConvertModel();
  auto qt = mp::QuadTerms{ {1.0}, {args[0]}, {args[1]} };
  ASSERT_HAS_CONSTRAINT( GetBackend(), mp::QuadConRange(
                           { mp::LinTerms{}, std::move(qt) },
    {5.0, 5.0} ) );
}

TEST_F(InterfaceTester_QuadraticConstraint, QP2Pass0) {
  auto modeler = mp::MakeEasyModeler(GetModel());
  auto vars0 = modeler.AddVars(4, -1.0, 11.0);
  auto x = vars0[0], y = vars0[1], z = vars0[2], t = vars0[3];
  modeler.AddAlgCon(-INFINITY,
                    (((5*x-2)^2) - (4*x-3)*(2*y-1) + ((3*x+2*z+8)^2))
                    * ((5*t-2)^2) / 4             // C++ operator precedence
                        + ((2*x-8)^2) - (y-z)*z + (x-3)*(x-2*z+5),
                    200);
  GetEnv().ParseOptionString("qp2pass=0");
  GetInterface().ConvertModel();
  {
    const auto vars0i = modeler.GetVarIndices(vars0);
    auto x = vars0i[0], y = vars0i[1], z = vars0i[2], t = vars0i[3];
    int u = t+1, v = t+2;            // aux vars
    // Check that we have the left factor of the 4th-degree term
    ASSERT_HAS_CONSTRAINT(
        GetBackend(),
        mp::QuadConEQ(
            { { {32, 6, 32, -1}, {x, y, z, v} },    // v: do we flatten the 2nd factor 1st?
             { {34, 4, -8, 12}, {x, z, x, x}, {x, z, y, z} } },
            {-65} ) );
    // The right factor
    ASSERT_HAS_CONSTRAINT(
        GetBackend(),
        mp::QuadConEQ(
            { { {-20, -1}, {t, u} },
             { {25}, {t}, {t} } },
            {-4} ) );
    // The upper-level constraint
    ASSERT_HAS_CONSTRAINT(
        GetBackend(),
        mp::QuadConRange(
            { { {-30, 6}, {x, z} },
             { {0.25, 5, 1, -2, -1}, {u, x, z, x, y}, {v, x, z, z, z} } },
            {-INFINITY, 151} ) );
  }
}

/// @todo How to join common code?
TEST_F(InterfaceTester_QuadraticConstraint, QP2Pass1) {
  auto modeler = mp::MakeEasyModeler(GetModel());
  auto vars0 = modeler.AddVars(4, -1.0, 11.0);
  auto x = vars0[0], y = vars0[1], z = vars0[2], t = vars0[3];
  modeler.AddAlgCon(-INFINITY,
                    (((5*x-2)^2) - (4*x-3)*(2*y-1) + ((3*x+2*z+8)^2))
                            * ((5*t-2)^2) / 4             // C++ operator precedence
                        + ((2*x-8)^2) - (y-z)*z + (x-3)*(x-2*z+5),
                    200);
  GetEnv().ParseOptionString("qp2pass=1");
  GetInterface().ConvertModel();
  {
    const auto vars0i = modeler.GetVarIndices(vars0);
    auto x = vars0i[0], y = vars0i[1], z = vars0i[2], t = vars0i[3];
    int u = t+1, v = t+2;            // aux vars
    // Check that we have the left factor of the 4th-degree term
    ASSERT_HAS_CONSTRAINT(
        GetBackend(),
        mp::QuadConEQ(
            { { {32, 6, 32, -1}, {x, y, z, v} },    // v: do we flatten the 2nd factor 1st?
             { {34, 4, -8, 12}, {x, z, x, x}, {x, z, y, z} } },
            {-65} ) );
    // The right factor
    ASSERT_HAS_CONSTRAINT(
        GetBackend(),
        mp::QuadConEQ(
            { { {-20, -1}, {t, u} },
             { {25}, {t}, {t} } },
            {-4} ) );
    // The upper-level constraint
    ASSERT_HAS_CONSTRAINT(
        GetBackend(),
        mp::QuadConRange(
            { { {-30, 6}, {x, z} },
             { {0.25, 5, 1, -2, -1}, {u, x, z, x, y}, {v, x, z, z, z} } },
            {-INFINITY, 151} ) );
  }
}


/// Backend accepting abs() and quadratic constraints natively
using InterfaceTester_AbsConstraint =
             InterfaceTesterWithBackendAcceptingConstraints<mp::AbsConstraint>;

/// abs(x) * y >= 12 for integer x in [-3, 5], y in [0, 5] (cvt:pre:
/// boundsbest=0): both factors of the submitted product keep the same
/// sign, so the bounds of both are submitted, also when one of them
/// (y) is a plain variable, which needs no context. The result of
/// abs() keeps [0, 5]. Before: it was free (with MP2NL, CPLEX then
/// rejected the product as nonconvex).
TEST_F(InterfaceTester_AbsConstraint, ProductOfAbsAndNonneg__absBounds) {
  auto& m = GetModel();
  const auto x = GetInterface().AddVars(1, -3.0, 5.0, mp::var::INTEGER)[0];
  const auto y = GetInterface().AddVars(1, 0.0, 5.0, mp::var::INTEGER)[0];
  auto con = m.AddCon(12.0, INFINITY);
  con.set_nonlinear_expr(m.MakeBinary(mp::expr::MUL,
      m.MakeUnary(mp::expr::ABS, m.MakeVariable(x)), m.MakeVariable(y)));
  GetInterface().ConvertModel();
  const auto& abs_cons = GetBackend().GetCons(
      mp::AbsConstraint(mp::AbsConstraint::Arguments{ x }));
  ASSERT_EQ(1u, abs_cons.size());
  const int r = abs_cons[0].GetResultVar();
  EXPECT_EQ(0.0, GetBackend().lb(r));
  EXPECT_EQ(5.0, GetBackend().ub(r));
}


/// Backend accepting a^x natively
using InterfaceTester_ExpAConstraint =
             InterfaceTesterWithBackendAcceptingConstraints<mp::ExpAConstraint>;

/// 1^x is the constant 1. As a^x with a = 1, its piecewise-linear
/// approximation would divide by log(a) = 0. 2^x stays a^x.
TEST_F(InterfaceTester_ExpAConstraint, PowOfBase1IsConstant) {
  auto modeler = mp::MakeEasyModeler(GetModel());
  auto x = modeler.AddVars(2, -2.0, 3.0);
  modeler.AddAlgCon(-INFINITY, x[0] + (1.0 ^ x[1]), 5.0);
  modeler.AddAlgCon(-INFINITY, x[0] + (2.0 ^ x[1]), 9.0);
  GetInterface().ConvertModel();
  const auto& expa = GetBackend().GetCons(
      mp::ExpAConstraint(mp::ExpAConstraint::Arguments{ 0 },
                         mp::ExpAConstraint::Parameters{ 2.0 }));
  ASSERT_EQ(1u, expa.size());
  EXPECT_EQ(2.0, expa[0].GetParameters()[0]);
}

/// The same through VisitPow(): a base that is a constant only after
/// conversion (x0 - x0 + 1).
TEST_F(InterfaceTester_ExpAConstraint, PowOfConvertedBase1IsConstant) {
  auto modeler = mp::MakeEasyModeler(GetModel());
  auto x = modeler.AddVars(2, -2.0, 3.0);
  modeler.AddAlgCon(-INFINITY,
                    x[0] + ((x[0] - x[0] + 1.0) ^ (x[1]*x[1])), 5.0);
  modeler.AddAlgCon(-INFINITY,
                    x[0] + ((x[0] - x[0] + 2.0) ^ (x[1]*x[1])), 9.0);
  GetInterface().ConvertModel();
  const auto& expa = GetBackend().GetCons(
      mp::ExpAConstraint(mp::ExpAConstraint::Arguments{ 0 },
                         mp::ExpAConstraint::Parameters{ 2.0 }));
  ASSERT_EQ(1u, expa.size());
  EXPECT_EQ(2.0, expa[0].GetParameters()[0]);
}

} // namespace
