/*
 Tests of a MIP interface

 Copyright (C) 2020 AMPL Optimization Inc

 Permission to use, copy, modify, and distribute this software and its
 documentation for any purpose and without fee is hereby granted,
 provided that the above copyright notice appear in all copies and that
 both that the copyright notice and this permission notice and warranty
 disclaimer appear in supporting documentation.

 The author and AMPL Optimization Inc disclaim all warranties with
 regard to this software, including all implied warranties of
 merchantability and fitness.  In no event shall the author be liable
 for any special, indirect or consequential damages or any damages
 whatsoever resulting from loss of use, data or profits, whether in an
 action of contract, negligence or other tortious action, arising out
 of or in connection with the use or performance of this software.

 Author: Gleb Belov <Gleb.Belov@monash.edu>
 */

#include <cmath>
#include <set>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "converter-mip-test.h"

// TODO adapt for interface-to-end test of any concrete backend


namespace {

using namespace mip_converter_test;

TEST(RedefsMIPTest, PureMILP__01__seemsPassedToBackendCorrectly) {
  MIPInstance milp {
    { { minimize_,
        { { 1, 1, 2.5 },
          { 0, 1, 2 } } } },
    { {  0.0,  0.0, -1.2 },
      {  1.0,  3.0,  5.2 },
      {  I_,   F_,   F_ } },
    {
      { { { 2, 0.0, 4 },
          { 0, 1,   2 } }, -INFINITY, 56.4 }
    }
  };
  mp::Env e;
  MIPConverterTester tester(e);
  feedInstance(tester, milp);
  tester.ConvertModel();
  ASSERT_TRUE(tester.ObjsEqual(milp));
  ASSERT_TRUE(tester.VarBoundsEqual(milp));
  ASSERT_TRUE(tester.NConstrEqual(milp));
}



////////////// Absorbing disjunctions into indicators (cvt:pre:disj2ind) //////////////

using mp::expr::OR;
using mp::expr::AND;
using mp::expr::NE;
using mp::expr::EQ;
using mp::expr::LE;
using mp::expr::LT;
using mp::expr::GE;
using mp::var::INTEGER;
using mp::var::CONTINUOUS;

/// b==1 ==> x<=3, as AMPL sends it: b!=1 || x<=3
template <class Tester>
void AddImplLE(Tester& t, int b, int x, double rhs) {
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(LE, x, rhs)) );
}

/// Check that the only indicator is \a ind,
/// on literal (b==bval), body x (cmp) rhs
template <class Ind>
void ExpectSingleIndicator(const std::vector<Ind>& inds,
                           int b, int bval, int x, double rhs) {
  ASSERT_EQ(1u, inds.size());
  EXPECT_EQ(b, inds[0].get_binary_var());
  EXPECT_EQ(bval, inds[0].get_binary_value());
  const auto& con = inds[0].get_constraint();
  ASSERT_EQ(1u, con.size());
  EXPECT_EQ(x, con.var(0));
  EXPECT_DOUBLE_EQ(rhs, con.rhs());
}

TEST(Disj2IndTest, ImplicationLE__becomesIndicatorOnB) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(), b, 1, x, 3);
  EXPECT_EQ(0, t.Backend().NumLinCons());
  EXPECT_EQ(0, t.NumUsed<mp::CondLinConLE>());
  EXPECT_EQ(0, t.NumUsed<mp::NotConstraint>());
}

TEST(Disj2IndTest, ImplicationLE__optionOff__indicatorOnAuxVar) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:disj2ind=0");
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinLE();
  ASSERT_EQ(1u, inds.size());
  EXPECT_NE(b, inds[0].get_binary_var());
  EXPECT_LE(1, t.Backend().NumLinCons());           // the OR row
  EXPECT_EQ(1, t.NumUsed<mp::CondLinConLE>());
}

TEST(Disj2IndTest, ImplicationLE__presolveOff__untouched) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:all=0");
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  EXPECT_EQ(1, t.NumUsed<mp::CondLinConLE>());
}

TEST(Disj2IndTest, ImplicationLE__bigM__singleRowNoAuxBinary) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  EXPECT_EQ(1, t.Backend().NumLinCons());           // x + 7b <= 10
  EXPECT_EQ(0, t.NumUsed<mp::CondLinConLE>());
}

TEST(Disj2IndTest, ImplicationWithZero__literalB0) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 0), t.Cmp(GE, x, 2)) );   // b==0 ==> x>=2
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinGE(), b, 0, x, 2);
}

TEST(Disj2IndTest, StrictInequality__usesComparisonEps) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  int c = t.Var(0, 1, INTEGER), y = t.Var(-10, 10, INTEGER);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(LT, x, 3)) );
  t.Add( t.Bin(OR, t.Cmp(NE, c, 1), t.Cmp(LT, y, 3)) );
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinLE();
  ASSERT_EQ(2u, inds.size());
  for (const auto& ind: inds) {
    EXPECT_TRUE(ind.get_binary_var()==b || ind.get_binary_var()==c);
    const double rhs_expected = ind.get_binary_var()==b ? 3-1e-4 : 2;
    EXPECT_DOUBLE_EQ(rhs_expected, ind.get_constraint().rhs());
  }
}

TEST(Disj2IndTest, ConjunctionConsequent__twoIndicatorsOnB) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10), y = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1),
               t.Bin(AND, t.Cmp(LE, x, 3), t.Cmp(GE, y, 1))) );
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(), b, 1, x, 3);
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinGE(), b, 1, y, 1);
  EXPECT_EQ(0, t.NumUsed<mp::AndConstraint>());
  EXPECT_EQ(0, t.Backend().NumLinCons());
}

TEST(Disj2IndTest, DisequalityConsequent__literalInDisjunctionRow) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(NE, x, 3)) );   // b==1 ==> x!=3
  t.ConvertModel();
  EXPECT_EQ(1u, t.Backend().GetIndicatorConstraintLinLE().size());
  EXPECT_EQ(1u, t.Backend().GetIndicatorConstraintLinGE().size());
  const auto& rows = t.Backend().GetLinConGE();
  ASSERT_EQ(1u, rows.size());                    // -b + q1 + q2 >= 0
  EXPECT_EQ(3u, rows[0].size());
  EXPECT_DOUBLE_EQ(0.0, rows[0].rhs());
  EXPECT_EQ(0, t.NumUsed<mp::CondLinConEQ>());
}

TEST(Disj2IndTest, SharedConsequent__notAbsorbed) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int a = t.Var(0, 1, INTEGER), b = t.Var(0, 1, INTEGER);
  int x = t.Var(-10, 10);
  AddImplLE(t, a, x, 3);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinLE();
  ASSERT_EQ(1u, inds.size());                    // on the shared result
  EXPECT_NE(a, inds[0].get_binary_var());
  EXPECT_NE(b, inds[0].get_binary_var());
}

TEST(Disj2IndTest, NativeOr__absorbedAnyway) {
  mp::Env e;
  Disj2IndTester t(e, kAccIndOr);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(), b, 1, x, 3);
  EXPECT_EQ(0u, t.Backend().GetOrConstraint().size());
}

TEST(Disj2IndTest, NativeConditionals__untouched) {
  mp::Env e;
  Disj2IndTester t(e, kAccIndOrCond);
  int b = t.Var(0, 1, INTEGER), x = t.Var(-10, 10);
  AddImplLE(t, b, x, 3);
  t.ConvertModel();
  EXPECT_EQ(1u, t.Backend().GetCondLinConLE().size());
  EXPECT_EQ(1u, t.Backend().GetOrConstraint().size());
  EXPECT_EQ(0, t.Backend().NumIndicators());
}

/// b==1 ==> x==5 with integer x in 1..9;
/// if \a fEnc, also (x!=2 && x!=7) || y>=4, forcing x's unary encoding
template <class Tester>
void AddUEncCase(Tester& t, int b, int x, bool fEnc) {
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(EQ, x, 5)) );
  if (fEnc) {
    int y = t.Var(1, 200);
    t.Add( t.Bin(OR, t.Bin(AND, t.Cmp(NE, x, 2), t.Cmp(NE, x, 7)),
                 t.Cmp(GE, y, 4)) );
  }
}

TEST(Disj2IndTest, UEncCandidate__noEncoding__absorbed) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(1, 9, INTEGER);
  AddUEncCase(t, b, x, false);
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinEQ(), b, 1, x, 5);
  EXPECT_EQ(0, t.NumUsed<mp::CondLinConEQ>());
}

TEST(Disj2IndTest, UEncCandidate__encoding__flagRowKept) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(1, 9, INTEGER);
  AddUEncCase(t, b, x, true);
  t.ConvertModel();
  EXPECT_EQ(0u, t.Backend().GetIndicatorConstraintLinEQ().size());
  EXPECT_EQ(3, t.NumUsed<mp::CondLinConEQ>());   // bridged by the encoding
}

TEST(Disj2IndTest, UEncCandidate__bitOff__notAbsorbed) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:disj2ind=3");
  int b = t.Var(0, 1, INTEGER), x = t.Var(1, 9, INTEGER);
  AddUEncCase(t, b, x, false);
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinEQ();
  ASSERT_EQ(1u, inds.size());
  EXPECT_NE(b, inds[0].get_binary_var());
}

TEST(Disj2IndTest, TwoConditionals__bit4__oneBinary) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:disj2ind=15");
  int x = t.Var(-10, 10), y = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(LE, x, 0), t.Cmp(LE, y, 0)) );   // x<=0 || y<=0
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinLE();
  ASSERT_EQ(2u, inds.size());
  EXPECT_EQ(inds[0].get_binary_var(), inds[1].get_binary_var());
  EXPECT_NE(inds[0].get_binary_value(), inds[1].get_binary_value());
  EXPECT_EQ(0, t.Backend().NumLinCons());
}

TEST(Disj2IndTest, TwoConditionals__default__notAbsorbed) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int x = t.Var(-10, 10), y = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(LE, x, 0), t.Cmp(LE, y, 0)) );
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinLE();
  ASSERT_EQ(2u, inds.size());
  EXPECT_NE(inds[0].get_binary_var(), inds[1].get_binary_var());
}


/// x in {0} union [2, 10] encoded as x >= 2b, x <= 10b (b binary),
/// as AMPL does for semicontinuous variables
template <class Tester>
void AddSemicontinuous(Tester& t, int x, int b) {
  t.Lin2(1.0, x, -2.0, b, 0.0, INFINITY);
  t.Lin2(1.0, x, -10.0, b, -INFINITY, 0.0);
}

TEST(VarBndTest, ComparisonInGap__reusesBinary) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int x = t.Var(0, 10), b = t.Var(0, 1, INTEGER), a = t.Var(0, 1, INTEGER);
  AddSemicontinuous(t, x, b);
  t.Add( t.Bin(OR, t.Cmp(NE, a, 1), t.Cmp(GE, x, 1)) );   // a==1 ==> x>=1
  t.Add( t.Bin(OR, t.Cmp(LE, x, 0.5), t.Cmp(NE, a, 0)) );  // a==0 ==> x<=0.5
  t.ConvertModel();
  EXPECT_EQ(0, t.Backend().NumIndicators());     // clauses on a, b only
  EXPECT_EQ(0, t.template NumUsed<mp::CondLinConGE>());
  EXPECT_EQ(0, t.template NumUsed<mp::CondLinConLE>());
}

TEST(VarBndTest, ThresholdAboveLowerBound__notDecided) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int x = t.Var(0, 10), b = t.Var(0, 1, INTEGER), a = t.Var(0, 1, INTEGER);
  AddSemicontinuous(t, x, b);
  t.Add( t.Bin(OR, t.Cmp(NE, a, 1), t.Cmp(GE, x, 3)) );   // 3 > L=2
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinGE(), a, 1, x, 3);
}

TEST(VarBndTest, OptionOff__notDecided) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:vbnd=0 cvt:pre:disj2ind=0");
  int x = t.Var(0, 10), b = t.Var(0, 1, INTEGER), a = t.Var(0, 1, INTEGER);
  AddSemicontinuous(t, x, b);
  t.Add( t.Bin(OR, t.Cmp(NE, a, 1), t.Cmp(GE, x, 1)) );
  t.ConvertModel();
  EXPECT_EQ(1, t.template NumUsed<mp::CondLinConGE>());
}

/// cvt:pre:all=0 switches off cvt:pre:domsync (vbnd) too:
/// x>=1 is not replaced by the semicontinuity binary b
/// (exact results with feasrelax and IIS, see their help)
TEST(VarBndTest, PreAllOff__notDecided) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:all=0");
  int x = t.Var(0, 10), b = t.Var(0, 1, INTEGER), a = t.Var(0, 1, INTEGER);
  AddSemicontinuous(t, x, b);
  t.Add( t.Bin(OR, t.Cmp(NE, a, 1), t.Cmp(GE, x, 1)) );
  t.ConvertModel();
  EXPECT_EQ(1, t.template NumUsed<mp::CondLinConGE>());
}

/// (x<=1 && y>=2) || (x>=5 && y<=0) || z>=3
template <class Tester>
void AddThreeTermGdp(Tester& t, int x, int y, int z) {
  t.Add( t.Bin(OR,
               t.Bin(OR, t.And2(t.Cmp(LE, x, 1), t.Cmp(GE, y, 2)),
                         t.And2(t.Cmp(GE, x, 5), t.Cmp(LE, y, 0))),
               t.Cmp(GE, z, 3)) );
}

TEST(Disj2IndTest, ThreeTermGdp__bit16__indicatorsOnDisjuncts) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:disj2ind=27");
  int x = t.Var(-10, 10), y = t.Var(-10, 10), z = t.Var(-10, 10);
  AddThreeTermGdp(t, x, y, z);
  t.ConvertModel();
  EXPECT_EQ(5, t.Backend().NumIndicators());
  EXPECT_EQ(0, t.template NumUsed<mp::CondLinConLE>());     // under the Ands
  EXPECT_EQ(1, t.template NumUsed<mp::CondLinConGE>());     // z>=3 only
  std::set<int> bins;
  for (const auto& ind: t.Backend().GetIndicatorConstraintLinLE())
    bins.insert(ind.get_binary_var());
  for (const auto& ind: t.Backend().GetIndicatorConstraintLinGE())
    bins.insert(ind.get_binary_var());
  EXPECT_EQ(3u, bins.size());                   // one per disjunct
}

TEST(Disj2IndTest, ThreeTermGdp__default__conjunctsReified) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int x = t.Var(-10, 10), y = t.Var(-10, 10), z = t.Var(-10, 10);
  AddThreeTermGdp(t, x, y, z);
  t.ConvertModel();
  EXPECT_EQ(2, t.template NumUsed<mp::CondLinConLE>());
}


/// b==1 ==> (x1==1 && x2==1) on binaries: Or(Not(b), And(x1, x2))
template <class Tester>
void AddImplOfConjunction(Tester& t, int b, int x1, int x2) {
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1),
               t.And2(t.Cmp(EQ, x1, 1), t.Cmp(EQ, x2, 1))) );
}

TEST(Disj2IndTest, OrOverAndOfBinaries__bit32__clauses) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:disj2ind=43");
  int b = t.Var(0, 1, INTEGER), x1 = t.Var(0, 1, INTEGER), x2 = t.Var(0, 1, INTEGER);
  AddImplOfConjunction(t, b, x1, x2);
  t.ConvertModel();
  EXPECT_EQ(0, t.template NumUsed<mp::AndConstraint>());
  EXPECT_EQ(2, t.Backend().NumLinCons());      // -b + xi >= 0
}

TEST(Disj2IndTest, OrOverAndOfBinaries__default__andKept) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x1 = t.Var(0, 1, INTEGER), x2 = t.Var(0, 1, INTEGER);
  AddImplOfConjunction(t, b, x1, x2);
  t.ConvertModel();
  EXPECT_EQ(1, t.template NumUsed<mp::AndConstraint>());
}


/// x == 0 || x >= 2  (x in [0, 10]): domain hole (0, 2);
/// a==1 ==> x >= 1  and  a==0 ==> x <= 0.5
template <class Tester>
void AddHoleCase(Tester& t, int x, int a) {
  t.Add( t.Bin(OR, t.Cmp(EQ, x, 0), t.Cmp(GE, x, 2)) );
  t.Add( t.Bin(OR, t.Cmp(NE, a, 1), t.Cmp(GE, x, 1)) );
  t.Add( t.Bin(OR, t.Cmp(LE, x, 0.5), t.Cmp(NE, a, 0)) );
}

TEST(VarBndTest, DomainHole__comparisonsShareOneBinary) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int x = t.Var(0, 10), a = t.Var(0, 1, INTEGER);
  AddHoleCase(t, x, a);
  t.ConvertModel();
  EXPECT_EQ(1, t.template NumUsed<mp::CondLinConGE>());    // x >= 2 only
  EXPECT_EQ(0, t.template NumUsed<mp::CondLinConLE>());
}

TEST(VarBndTest, DomainHole__optionBitOff__separateComparisons) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:domsync=1 cvt:pre:disj2ind=0");
  int x = t.Var(0, 10), a = t.Var(0, 1, INTEGER);
  AddHoleCase(t, x, a);
  t.ConvertModel();
  EXPECT_EQ(2, t.template NumUsed<mp::CondLinConGE>());    // x >= 2, x >= 1
}

}


/// cvt:pre:auxint: implied-integer auxiliaries submitted as continuous
TEST(AuxIntTest, IfThenOfIntegers__continuousSubmitted_integerInside) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 10, INTEGER),
      y = t.Var(0, 10, INTEGER);
  auto ite = t.If(t.Cmp(EQ, b, 1), x, y);
  t.Minimize(ite);
  t.Add( t.CmpE(GE, ite, 4.5) );        // integer result: >= 5
  t.ConvertModel();
  // The if-then result, and the root comparison's result fixed to 1
  EXPECT_EQ(2, t.NumAuxVars(INTEGER, CONTINUOUS));
  EXPECT_EQ(0, t.NumAuxVars(INTEGER, INTEGER));
  int r = y+1;                           // the if-then result
  EXPECT_EQ(INTEGER, t.InternalType(r));
  EXPECT_EQ(CONTINUOUS, t.Backend().type(r));
  int nrows = 0;
  for (const auto& lc: t.Backend().GetLinConGE())
    if (1 == lc.size() && r == lc.pvars()[0]) {
      EXPECT_EQ(5.0, lc.lb() / lc.pcoefs()[0]);  // rounded as for an integer
      ++nrows;
    }
  EXPECT_EQ(1, nrows);
}

TEST(AuxIntTest, OptionOn__integerSubmitted) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:auxint=1");
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 10, INTEGER),
      y = t.Var(0, 10, INTEGER);
  t.Minimize( t.If(t.Cmp(EQ, b, 1), x, y) );
  t.ConvertModel();
  EXPECT_EQ(0, t.NumAuxVars(INTEGER, CONTINUOUS));
  EXPECT_EQ(1, t.NumAuxVars(INTEGER, INTEGER));
}

TEST(AuxIntTest, IfThenOfContinuous__continuous) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 10), y = t.Var(0, 10, INTEGER);
  t.Minimize( t.If(t.Cmp(EQ, b, 1), x, y) );
  t.ConvertModel();
  EXPECT_EQ(0, t.NumAuxVars(INTEGER, CONTINUOUS));
  EXPECT_EQ(0, t.NumAuxVars(INTEGER, INTEGER));
}

/// redefvar_01: y <= 4 || (if b==0 then 1 else 0),
/// the if-then result becomes an indicator binary (cvt:pre:disj2ind)
TEST(AuxIntTest, IfThenAsIndicatorBinary__binary) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), y = t.Var(0, 10);
  t.Add( t.Bin(OR, t.Cmp(LE, y, 4), t.CmpE(NE, t.IfC(t.Cmp(EQ, b, 0), 1, 0), 0)) );
  t.ConvertModel();
  ASSERT_LE(1, t.Backend().NumIndicators());
  for (const auto& ic: t.Backend().GetIndicatorConstraintLinLE()) {
    auto bv = ic.get_binary_var();
    EXPECT_EQ(INTEGER, t.Backend().type(bv));
    EXPECT_EQ(0.0, t.Backend().lb(bv));
    EXPECT_EQ(1.0, t.Backend().ub(bv));
  }
}

TEST(AuxIntTest, ComparisonResults__integer) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:disj2ind=0");
  int x = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(GE, x, 1), t.Cmp(LE, x, -1)) );   // big-M
  t.ConvertModel();
  EXPECT_EQ(2, t.NumAuxVars(INTEGER, INTEGER));       // the 2 results
  EXPECT_EQ(1, t.NumAuxVars(INTEGER, CONTINUOUS));    // OR result, fixed
}

TEST(AuxIntTest, CountResult__continuous) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-10, 10);
  t.Minimize( t.Count2(t.Cmp(GE, x, 1), t.Cmp(LE, x, -1)) );
  t.ConvertModel();
  EXPECT_EQ(2, t.NumAuxVars(INTEGER, INTEGER));       // comparison results
  EXPECT_EQ(1, t.NumAuxVars(INTEGER, CONTINUOUS));    // count
}

TEST(AuxIntTest, FixedIntVar__continuousSubmittedOnly) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(3, 3, INTEGER), y = t.Var(0, 10, INTEGER);
  t.Lin2(1.0, x, 1.0, y, -INFINITY, 8.0);
  t.ConvertModel();
  EXPECT_EQ(CONTINUOUS, t.Backend().type(x));
  EXPECT_EQ(INTEGER, t.InternalType(x));
  EXPECT_EQ(INTEGER, t.Backend().type(y));
}


/// Big-M for  b==0 ==> y >= 0  where y's best-known lower bound is 0
/// (unsubmitted): the row must stay, else y is free in the solver
TEST(BigMTest, ImpliedByBestBoundsOnly__rowKept) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int b = t.Var(0, 1, INTEGER), x = t.Var(50, 270, INTEGER);
  auto& m = t.GetModel();
  auto ite = m.MakeIf(t.Cmp(EQ, b, 1), m.MakeVariable(x),
                      m.MakeNumericConstant(0.0));
  t.Minimize(ite);
  t.ConvertModel();
  int r = -1;                                   // the if-then result:
  for (int v=t.Backend().NumVars(); --v > x; )  // integer inside, not fixed
    if (INTEGER == t.InternalType(v) && t.Backend().lb(v) < t.Backend().ub(v))
      r = v;
  ASSERT_GE(r, 0);
  // A row bounding y from below by a constant, i.e.,
  // its other variables (the else constant) are fixed
  auto IsLowerRowOnR = [&t, r](const auto& lc, double sign) {
    bool has_r = false;
    for (size_t i=0; i<lc.size(); ++i) {
      if (r == lc.pvars()[i]) {
        if (sign * lc.pcoefs()[i] <= 0.0)
          return false;
        has_r = true;
      } else if (t.Backend().lb(lc.pvars()[i]) != t.Backend().ub(lc.pvars()[i]))
        return false;
    }
    return has_r;
  };
  int nrows = 0;
  for (const auto& lc: t.Backend().GetLinConGE())
    nrows += IsLowerRowOnR(lc, 1.0);
  for (const auto& lc: t.Backend().GetLinConLE())
    nrows += IsLowerRowOnR(lc, -1.0);
  for (const auto& lc: t.Backend().GetLinConRange())
    nrows += IsLowerRowOnR(lc, 1.0) && lc.lb() > -1e20;
  EXPECT_EQ(1, nrows);
}


/// Warning "BigMLarge" for the big-M linearization of
/// b==1 ==> x <= 5 with x in [0, ub]: M = ub - 5
std::pair<int, std::string> BigMWarning(double ub) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, ub);
  AddImplLE(t, b, x, 5.0);
  t.Minimize( t.GetModel().MakeVariable(x) );
  t.ConvertModel();
  return e.GetWarning("BigMLarge");
}

/// Warned for M = e^40 - 5 (as from the derived bound of exp(x) at
/// x <= 40), with the note that the rhs 5 is lost; not for M ~ 1e3
TEST(BigMTest, LargeBigM__warnedWithRhsLost__smallNot) {
  const auto w = BigMWarning(2.3538526683725539e17);
  EXPECT_EQ(1, w.first);
  EXPECT_NE(std::string::npos, w.second.find("cvt:bigM_max"));
  EXPECT_NE(std::string::npos, w.second.find("lost"));   // e^40 - 5 == e^40
  EXPECT_EQ(0, BigMWarning(1e3).first);
}


/// Solution check of integrality: absolute tolerance sol:chk:inttol
/// and relative tolerance sol:chk:inttolrel.
/// Returns the solution check's verdict on value \a xval
/// of a single integer variable; with chk:fail, \a report gets
/// the check's report.
bool CheckIntVal(double xval, std::string* report=nullptr,
                 const char* opts="") {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear,
                   (std::string(report ? "chk:fail " : "") + opts).c_str());
  int x = t.Var(-1e15, 1e15, INTEGER);
  t.Minimize( t.GetModel().MakeVariable(x) );
  t.ConvertModel();
  std::vector<double> sol(t.Backend().NumVars(), 0.0);
  sol.at(x) = xval;
  try {
    return t.GetFlatCvt().CheckSolution(sol, {}, {}, nullptr);
  } catch (const std::exception& exc) {
    if (report)
      *report = exc.what();
    return false;
  }
}

/// Whether CheckIntVal(xval, opts) reports a variable integrality violation
bool IntViolReported(double xval, const char* opts="") {
  std::string report;
  bool ok = CheckIntVal(xval, &report, opts);
  return !ok && std::string::npos != report.find("variable integrality");
}

TEST(SolCheckTest, Integrality__fractionalAwayFromZero__reported) {
  for (double v: {10.5, 40.8163, -6.142857, 999.5})
    EXPECT_TRUE(IntViolReported(v)) << v;
}

TEST(SolCheckTest, Integrality__belowOne__reported) {
  for (double v: {0.3, -0.3, 0.5, -0.5})    // +-0.5 were missed before
    EXPECT_TRUE(IntViolReported(v)) << v;
}

TEST(SolCheckTest, Integrality__withinAbsTol__accepted) {
  for (double v: {0.0, 10.0, 1.0 + 1e-7, -25.0 - 9e-6, 7.0 + 9e-5,
                  999.0 + 1e-12})
    EXPECT_TRUE(CheckIntVal(v)) << v;
}

TEST(SolCheckTest, Integrality__inttolOption__absolute) {
  EXPECT_TRUE(IntViolReported(100.001));
  EXPECT_TRUE(CheckIntVal(100.001, nullptr, "chk:inttol=0.01"));
  EXPECT_TRUE(IntViolReported(100.02, "chk:inttol=0.01"));
}

TEST(SolCheckTest, Integrality__inttolHalf__checkOff) {
  for (double v: {0.5, -0.5, 10.5, 0.3, 1e15 + 0.5})
    EXPECT_TRUE(CheckIntVal(v, nullptr, "chk:inttol=0.5")) << v;
}

TEST(SolCheckTest, Integrality__relaxed__notChecked) {
  EXPECT_TRUE(IntViolReported(10.5));                    // control
  EXPECT_TRUE(CheckIntVal(10.5, nullptr, "alg:relax=1"));
}

/// Floating-point noise of large values: reported by default
/// (absolute tolerance only), excused by a relative tolerance
TEST(SolCheckTest, Integrality__largeValues__relativeTol) {
  double v = 1e12;                     // spacing of doubles: 1.2e-4
  for (int k=3; k--; )
    v = std::nextafter(v, 2e12);       // 1e12 + 3.7e-4
  const char* rel = "chk:inttolrel=1e-14";
  EXPECT_TRUE(IntViolReported(v));               // default: relative off
  EXPECT_TRUE(CheckIntVal(v, nullptr, rel));     // tolerance 0.01
  EXPECT_TRUE(IntViolReported(1e10 + 0.005, rel));  // tolerance 1e-4
  EXPECT_TRUE(CheckIntVal(1e11 + 5e-4, nullptr, rel));  // tolerance 1e-3
  EXPECT_TRUE(IntViolReported(1e11 + 2e-3, rel));
  EXPECT_TRUE(IntViolReported(1e13 + 0.5, rel));    // tolerance 0.1
  EXPECT_TRUE(IntViolReported(1e6 + 0.001, rel));   // tolerance 1e-4
}

/// Solution check report: hint how to get AMPL names, unless AMPL passed them
TEST(SolCheckTest, Report__auxfilesHint__onlyWithoutNames) {
  std::string report;
  EXPECT_FALSE(CheckIntVal(10.5, &report));
  EXPECT_NE(std::string::npos, report.find("_auxfiles rc;")) << report;
  mp::Env e;                            // with AMPL names: no hint
  e.set_ampl_names_read(true);
  Disj2IndTester t(e, kAccLinear, "chk:fail");
  int x = t.Var(-1000, 1000, INTEGER);
  t.Minimize( t.GetModel().MakeVariable(x) );
  t.ConvertModel();
  std::vector<double> sol(t.Backend().NumVars(), 0.0);
  sol.at(x) = 10.5;
  report.clear();
  try {
    t.GetFlatCvt().CheckSolution(sol, {}, {}, nullptr);
  } catch (const std::exception& exc) {
    report = exc.what();
  }
  EXPECT_NE(std::string::npos, report.find("variable integrality")) << report;
  EXPECT_EQ(std::string::npos, report.find("_auxfiles")) << report;
}

/// An auxiliary integer variable (comparison result of a disjunction)
/// at a fractional value is reported as "aux var integrality".
TEST(SolCheckTest, Integrality__auxVar__reported) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:disj2ind=0 chk:fail");
  int x = t.Var(-10, 10);
  t.Add( t.Bin(OR, t.Cmp(GE, x, 1), t.Cmp(LE, x, -1)) );   // big-M
  t.ConvertModel();
  const auto& m = t.GetFlatCvt().GetModel();
  std::vector<double> sol(t.Backend().NumVars(), 0.0);
  sol.at(x) = 5.0;                       // satisfies x >= 1
  int naux = 0;
  for (int v=m.num_vars(); v--; )
    if (!m.is_var_original(v) && INTEGER == t.Backend().type(v)
        && t.Backend().lb(v) < t.Backend().ub(v)) {
      sol[v] = 0.5;
      ++naux;
    }
  ASSERT_LE(1, naux);
  std::string report;
  try {                                 // chk:fail: throws the report
    t.GetFlatCvt().CheckSolution(sol, {}, {}, nullptr);
  } catch (const std::exception& exc) {
    report = exc.what();
  }
  EXPECT_NE(std::string::npos, report.find("aux var integrality")) << report;
}


/// cvt:pre:boundsbest 2/3: best-known bounds split between the variables
/// of smooth nonlinear expressions and the others.
/// y1 = if b then x else 0 (linear part), y2 = exp(z) (smooth nonlinear).
template <class Tester>
void AddSplitModel(Tester& t, int& y1pos, int& y2pos) {
  int b = t.Var(0, 1, INTEGER), x = t.Var(1, 5, INTEGER), z = t.Var(0, 2);
  auto& m = t.GetModel();
  auto ite = m.MakeIf(t.Cmp(EQ, b, 1), m.MakeVariable(x),
                      m.MakeNumericConstant(0.0));
  auto ex = m.MakeUnary(mp::expr::EXP, m.MakeVariable(z));
  t.Minimize( m.MakeBinary(mp::expr::ADD, ite, ex) );
  y1pos = z+1;      // the two results are the first auxiliaries
  y2pos = z+2;
}

TEST(BoundsBestTest, Mode2__nonlinearKeepsHardBounds) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:boundsbest=2");
  int y1, y2;
  AddSplitModel(t, y1, y2);
  t.ConvertModel();
  int nbest_lin = 0, nhard_nl = 0;
  for (int v=t.Backend().NumVars(); --v > 2; ) {
    bool bounded = t.Backend().ub(v) < 1e20 && t.Backend().lb(v) > -1e20;
    if (INTEGER == t.InternalType(v)) nbest_lin += bounded;   // if-then result
    else nhard_nl += !bounded;                                // exp result
  }
  EXPECT_EQ(1, nbest_lin);
  EXPECT_LE(1, nhard_nl);
}

TEST(BoundsBestTest, Mode3__onlyNonlinearGetsBestBounds) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:boundsbest=3");
  int y1, y2;
  AddSplitModel(t, y1, y2);
  t.ConvertModel();
  int nhard_lin = 0, nbest_nl = 0;
  for (int v=t.Backend().NumVars(); --v > 2; ) {
    bool bounded = t.Backend().ub(v) < 1e20 && t.Backend().lb(v) > -1e20;
    if (INTEGER == t.InternalType(v)) nhard_lin += !bounded;
    else nbest_nl += bounded;
  }
  EXPECT_EQ(1, nhard_lin);
  EXPECT_LE(1, nbest_nl);
}


TEST(BoundsBestTest, Mode0__allHardBounds) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:boundsbest=0");
  int y1, y2;
  AddSplitModel(t, y1, y2);
  t.ConvertModel();
  int nbounded = 0;
  for (int v=t.Backend().NumVars(); --v > 2; )
    if (t.Backend().lb(v) < t.Backend().ub(v))          // not fixed
      nbounded += t.Backend().ub(v) < 1e20 || t.Backend().lb(v) > -1e20;
  EXPECT_EQ(0, nbounded);         // if-then and exp results are free
}

TEST(BoundsBestTest, Mode1__allBestBounds) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:boundsbest=1");
  int y1, y2;
  AddSplitModel(t, y1, y2);
  t.ConvertModel();
  int nbounded_int = 0, nexp = 0;                // if-then result; exp result
  for (int v=t.Backend().NumVars(); --v > 2; ) {
    if (INTEGER == t.InternalType(v))
      nbounded_int += t.Backend().lb(v) == 0.0 && t.Backend().ub(v) == 5.0;
    else if (t.Backend().lb(v) < t.Backend().ub(v))   // exp result: its
      nexp += t.Backend().lb(v) == 1.0                 // best-known bounds
          && t.Backend().ub(v) < 7.4;                  // from the PL approx.
  }
  EXPECT_EQ(1, nbounded_int);
  EXPECT_EQ(1, nexp);
}


/// Explicified expressions (cvt:expr:nlassign=1, exp(z) used twice):
/// the exp result is assigned by an NLAssign and is a nonlinear result;
/// the if-then result (used twice too) is an "other" result.
template <class Tester>
void AddDuplicatedExprModel(Tester& t) {
  int b = t.Var(0, 1, INTEGER), x = t.Var(1, 5, INTEGER), z = t.Var(0, 2);
  auto& m = t.GetModel();
  auto ite = m.MakeIf(t.Cmp(EQ, b, 1), m.MakeVariable(x),
                      m.MakeNumericConstant(0.0));
  auto ex = m.MakeUnary(mp::expr::EXP, m.MakeVariable(z));
  t.Minimize( m.MakeBinary(mp::expr::ADD, ite, ex) );
  t.Add( t.CmpE(LE, m.MakeBinary(mp::expr::ADD, ite, ex), 6.0) );   // again
}

/// Submitted bounds of the explicified exp result and the if-then result
template <class Tester>
void SplitBounds(Tester& t, bool& ite_lb_best, bool& exp_lb_best) {
  ite_lb_best = exp_lb_best = false;
  const auto& expl = t.Backend().Explicified();
  ASSERT_LE(1, (int)expl.size());
  for (int v: expl)
    if (INTEGER != t.InternalType(v))
      exp_lb_best = 0.99 < t.Backend().lb(v)        // best-known lb of exp
          && t.Backend().lb(v) <= 1.0;               // (z >= 0), widened by funcbndtol
  for (int v=t.Backend().NumVars(); --v > 2; )
    if (INTEGER == t.InternalType(v) && t.Backend().lb(v) < t.Backend().ub(v))
      ite_lb_best = t.Backend().ub(v) == 5.0;
}

TEST(BoundsBestExprTest, Mode0) {
  mp::Env e;
  ExprTester t(e, "cvt:expr:nlassign=1 cvt:pre:boundsbest=0");
  AddDuplicatedExprModel(t);
  t.ConvertModel();
  bool ite, ex;
  SplitBounds(t, ite, ex);
  EXPECT_FALSE(ite);
  EXPECT_FALSE(ex);
}

TEST(BoundsBestExprTest, Mode1) {
  mp::Env e;
  ExprTester t(e, "cvt:expr:nlassign=1 cvt:pre:boundsbest=1");
  AddDuplicatedExprModel(t);
  t.ConvertModel();
  bool ite, ex;
  SplitBounds(t, ite, ex);
  EXPECT_TRUE(ite);
  EXPECT_TRUE(ex);
}

TEST(BoundsBestExprTest, Mode2__explicifiedNonlinearHard) {
  mp::Env e;
  ExprTester t(e, "cvt:expr:nlassign=1 cvt:pre:boundsbest=2");
  AddDuplicatedExprModel(t);
  t.ConvertModel();
  bool ite, ex;
  SplitBounds(t, ite, ex);
  EXPECT_TRUE(ite);
  EXPECT_FALSE(ex);
}

TEST(BoundsBestExprTest, Mode3__onlyExplicifiedNonlinearBest) {
  mp::Env e;
  ExprTester t(e, "cvt:expr:nlassign=1 cvt:pre:boundsbest=3");
  AddDuplicatedExprModel(t);
  t.ConvertModel();
  bool ite, ex;
  SplitBounds(t, ite, ex);
  EXPECT_FALSE(ite);
  EXPECT_TRUE(ex);
}


/// cvt:pre:boundsbest=4: decided by the submitted model's class

TEST(BoundsBestTest, Mode4__approximatedNonlinear__linearModel__best) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:boundsbest=4");   // exp is PL-approximated
  int y1, y2;
  AddSplitModel(t, y1, y2);
  t.ConvertModel();
  EXPECT_FALSE(t.GetFlatCvt().GetModel().is_submitted_model_nonlinear());
  int nbounded_int = 0, nexp = 0;
  for (int v=t.Backend().NumVars(); --v > 2; ) {
    if (INTEGER == t.InternalType(v))
      nbounded_int += t.Backend().lb(v) == 0.0 && t.Backend().ub(v) == 5.0;
    else if (t.Backend().lb(v) < t.Backend().ub(v))
      nexp += t.Backend().lb(v) == 1.0 && t.Backend().ub(v) < 7.4;
  }
  EXPECT_EQ(1, nbounded_int);
  EXPECT_EQ(1, nexp);
}

TEST(BoundsBestExprTest, Mode4__nonlinearSubmitted__hard) {
  mp::Env e;
  ExprTester t(e, "cvt:expr:nlassign=1 cvt:pre:boundsbest=4");  // exp submitted
  AddDuplicatedExprModel(t);
  t.ConvertModel();
  EXPECT_TRUE(t.GetFlatCvt().GetModel().is_submitted_model_nonlinear());
  bool ite, ex;
  SplitBounds(t, ite, ex);
  EXPECT_FALSE(ite);
  EXPECT_FALSE(ex);
}

TEST(BoundsBestExprTest, Mode4__linearSubmitted__best) {
  mp::Env e;
  ExprTester t(e, "cvt:expr:nlassign=1 cvt:pre:boundsbest=4");
  int b = t.Var(0, 1, INTEGER), x = t.Var(1, 5, INTEGER);
  auto& m = t.GetModel();
  auto ite = m.MakeIf(t.Cmp(EQ, b, 1), m.MakeVariable(x),
                      m.MakeNumericConstant(0.0));
  t.Minimize(ite);
  t.Add( t.CmpE(LE, ite, 4.0) );                        // used twice
  t.ConvertModel();
  EXPECT_FALSE(t.GetFlatCvt().GetModel().is_submitted_model_nonlinear());
  int nbounded_int = 0;
  for (int v=t.Backend().NumVars(); --v > 1; )
    if (INTEGER == t.InternalType(v) && t.Backend().lb(v) < t.Backend().ub(v))
      nbounded_int += t.Backend().ub(v) <= 5.0 && t.Backend().lb(v) >= 0.0;
  EXPECT_EQ(1, nbounded_int);
}


////////////// Piecewise-linear terms: PL -> SOS2 -> MIP //////////////

/// Maximize abs(x) for x in [-10, 10] fixed to \a value
/// by a linear row, i.e., after the PL constraint is created.
/// @return the result variable of the PL term
int ConvertAbsOfFixedArg(PLTester& t, double value) {
  int x = t.Var(-10, 10);
  t.Maximize(t.AbsPL(x));
  t.Fix(x, value);
  t.ConvertModel();
  const auto& obj = t.Backend().ObjVars();
  EXPECT_EQ(1u, obj.size());
  return obj.empty() ? -1 : obj[0];
}

/// Expect the PL term's result \a y fixed at \a value without SOS2
void ExpectFixedResultNoSOS2(PLTester& t, int y, double value) {
  ASSERT_LE(0, y);
  EXPECT_EQ(value, t.Backend().lb(y));
  EXPECT_EQ(value, t.Backend().ub(y));
  EXPECT_EQ(0, t.NumUsed<mp::SOS2Constraint>());
  EXPECT_EQ(0, t.Backend().NumIntVars());
  EXPECT_TRUE(t.Backend().GetSOS2Constraint().empty());
}

TEST(PLTest, ArgFixedAtBreakpoint__accSos2Off__resultFixed) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int y = ConvertAbsOfFixedArg(t, 0.0);
  ExpectFixedResultNoSOS2(t, y, 0.0);
}

TEST(PLTest, ArgFixedAtEndBreakpoint__accSos2Off__resultFixed) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int y = ConvertAbsOfFixedArg(t, -1.0);
  ExpectFixedResultNoSOS2(t, y, 1.0);
}

TEST(PLTest, ArgFixedBeyondBreakpoints__accSos2Off__resultFixed) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int y = ConvertAbsOfFixedArg(t, 2.0);
  ExpectFixedResultNoSOS2(t, y, 2.0);
}

TEST(PLTest, ArgFixedBeyondBreakpoints__nativeSOS2__noSOS2Submitted) {
  mp::Env e;
  PLTester t(e, kAccLinearSOS2);
  int y = ConvertAbsOfFixedArg(t, 2.0);
  ExpectFixedResultNoSOS2(t, y, 2.0);
}

TEST(PLTest, OneSegmentInDomain__accSos2Off__linearEquality) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int x = t.Var(0.5, 0.7);
  t.Maximize(t.AbsPL(x));
  t.ConvertModel();
  EXPECT_EQ(0, t.NumUsed<mp::SOS2Constraint>());
  EXPECT_EQ(2, t.Backend().NumVars());                  // x, abs(x)
  ASSERT_EQ(1u, t.Backend().GetLinConEQ().size());
}

TEST(PLTest, Nonconvex__accSos2Off__logarithmicBinaries) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int x = t.Var(-10, 10);
  t.Maximize(t.AbsPL(x));
  t.ConvertModel();
  EXPECT_EQ(1, t.NumUsed<mp::SOS2Constraint>());        // converted
  EXPECT_TRUE(t.Backend().GetSOS2Constraint().empty());
  EXPECT_EQ(1, t.Backend().NumIntVars());               // ceil(log2(2))
}

TEST(PLTest, Nonconvex__nativeSOS2__submitted) {
  mp::Env e;
  PLTester t(e, kAccLinearSOS2);
  int x = t.Var(-10, 10);
  t.Maximize(t.AbsPL(x));
  t.ConvertModel();
  const auto& sos2 = t.Backend().GetSOS2Constraint();
  ASSERT_EQ(1u, sos2.size());
  EXPECT_EQ(3u, sos2[0].get_vars().size());
  EXPECT_EQ(0, t.Backend().NumIntVars());
}

TEST(PLTest, BoundedArg__resultBoundsFromDomain) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int x = t.Var(-3, 2);
  t.Minimize(t.AbsPL(x));                               // convex: keeps y
  t.ConvertModel();
  ASSERT_EQ(1u, t.Backend().ObjVars().size());
  int y = t.Backend().ObjVars()[0];
  // Best-known bounds (submitted only with cvt:pre:boundsbest)
  EXPECT_EQ(0.0, t.GetFlatCvt().lb(y));                 // at x=0
  EXPECT_EQ(3.0, t.GetFlatCvt().ub(y));                 // at x=-3
}

/// Max abs coefficient in the linear equalities
double MaxAbsEQCoef(PLTester& t) {
  double m = 0.0;
  for (const auto& lc: t.Backend().GetLinConEQ())
    for (size_t i=0; i<lc.size(); ++i)
      m = std::max(m, std::fabs(lc.pcoefs()[i]));
  return m;
}

/// Maximize abs(x) for unbounded x
void ConvertAbsOfUnboundedArg(PLTester& t) {
  int x = t.Var(-INFINITY, INFINITY);
  t.Maximize(t.AbsPL(x));
  t.ConvertModel();
}

TEST(PLTest, UnboundedArg__accSos2Off__error) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  EXPECT_THROW(ConvertAbsOfUnboundedArg(t), mp::Error);
}

/// The error names the unbounded argument (here the first variable)
TEST(PLTest, UnboundedArg__accSos2Off__errorNamesArgument) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  try {
    ConvertAbsOfUnboundedArg(t);
    ADD_FAILURE() << "no error";
  } catch (const mp::Error& err) {
    EXPECT_NE(std::string::npos,
              std::string(err.what()).find("argument _svar[1] of"))
        << err.what();
  }
}

TEST(PLTest, BoundedArgBeyond1e6__accSos2Off__argBoundsUsed) {
  mp::Env e;
  PLTester t(e, kAccLinear);
  int x = t.Var(-1e7, 1e7);                             // no cut to +-1e6
  t.Maximize(t.AbsPL(x));
  t.ConvertModel();
  EXPECT_EQ(1e7, MaxAbsEQCoef(t));
  EXPECT_EQ(0u, e.GetWarningsMap().count("PLDomain"));
}

TEST(PLTest, UnboundedArg__accSos2Off__plDomainOption) {
  mp::Env e;
  PLTester t(e, kAccLinear, "cvt:pl:domain=100");
  ConvertAbsOfUnboundedArg(t);
  EXPECT_EQ(100.0, MaxAbsEQCoef(t));
  EXPECT_EQ(1u, e.GetWarningsMap().count("PLDomain"));
}

TEST(PLTest, UnboundedArg__nativeSOS2__rays) {
  mp::Env e;
  PLTester t(e, kAccLinearSOS2);
  ConvertAbsOfUnboundedArg(t);
  ASSERT_EQ(1u, t.Backend().GetSOS2Constraint().size());
  const auto& sos = t.Backend().GetSOS2Constraint()[0];
  ASSERT_EQ(5, sos.size());                    // ray, 3 points, ray
  for (int i : {0, 4})
    EXPECT_EQ(INFINITY, t.GetFlatCvt().ub(sos.get_vars()[i]));
  EXPECT_EQ(1.0, MaxAbsEQCoef(t));             // no 1e6 coefficients
  EXPECT_EQ(0u, e.GetWarningsMap().count("PLDomain"));
}

TEST(PLTest, UnboundedArg__nativeSOS2__plDomainOption) {
  mp::Env e;
  PLTester t(e, kAccLinearSOS2, "cvt:pl:domain=100");
  ConvertAbsOfUnboundedArg(t);
  ASSERT_EQ(1u, t.Backend().GetSOS2Constraint().size());
  EXPECT_EQ(3, t.Backend().GetSOS2Constraint()[0].size());
  EXPECT_EQ(100.0, MaxAbsEQCoef(t));           // old behavior: no rays
  EXPECT_EQ(0u, e.GetWarningsMap().count("PLDomain"));
}


/// floor, ceil, round, div, mod and integer products for MIP
TEST(IntOpsTest, Floor__integerResultAndTwoRows) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(0.3, 7.6);
  t.Minimize( t.Un(mp::expr::FLOOR, x) );
  t.ConvertModel();
  int r = x+1;                                 // floor(x)
  EXPECT_EQ(INTEGER, t.Backend().type(r));     // required, not implied
  EXPECT_EQ(0.0, t.GetFlatCvt().lb(r));
  EXPECT_EQ(7.0, t.GetFlatCvt().ub(r));
  EXPECT_EQ(2, t.Backend().NumLinCons());      // r <= x <= r+1-eps
}

TEST(IntOpsTest, FloorOfInteger__identity) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-3, 7, INTEGER);
  t.Minimize( t.Un(mp::expr::FLOOR, x) );
  t.ConvertModel();
  EXPECT_EQ(0, t.NumUsed<mp::FloorConstraint>());
  EXPECT_EQ(0, t.Backend().NumLinCons());
}

TEST(IntOpsTest, DivVariableDivisor__exactProduct) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-20, 20, INTEGER), y = t.Var(1, 5, INTEGER);
  t.Minimize( t.BinN(mp::expr::TRUNC_DIV, x, y) );
  t.ConvertModel();
  EXPECT_EQ(1, t.NumUsed<mp::MulConstraint>());          // y * q
  EXPECT_EQ(0, t.NumUsed<mp::PowConstExpConstraint>());  // not approximated
}

TEST(IntOpsTest, Round__evenOddDecomposition) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-2.6, 3.4);
  t.Minimize( t.Round(x, 0) );
  t.ConvertModel();
  // r = 2m + p, and two rows |x - r| <= 1/2 - eps*p
  EXPECT_EQ(3, t.Backend().NumLinCons());
  EXPECT_EQ(2, t.NumAuxVars(INTEGER, INTEGER) - 1);       // m, p (+ r)
}

TEST(IntOpsTest, IntProdBits0__productApproximated) {
  // The product of the division is approximated by squares:
  // (x+y)^2 and (x-y)^2 (cvt:mip:prodsq=1, default),
  // (x+y)^2, x^2 and y^2 with prodsq=0
  for (int prodsq: {1, 0}) {
    mp::Env e;
    Disj2IndTester t(e, kAccLinear, prodsq
                     ? "cvt:mip:intprodbits=0"
                     : "cvt:mip:intprodbits=0 cvt:mip:prodsq=0");
    int x = t.Var(-20, 20, INTEGER), y = t.Var(1, 5, INTEGER);
    t.Minimize( t.BinN(mp::expr::TRUNC_DIV, x, y) );
    t.ConvertModel();
    EXPECT_EQ(prodsq ? 2 : 3, t.NumUsed<mp::PowConstExpConstraint>())
        << "prodsq=" << prodsq;
  }
}



////////////// NL output: items kept for Convert2NL() //////////////

/// x + y >= 0 complements x >= 0
static void AddLinCompl(ExprTester& t) {
  int x = t.Var(0, 10), y = t.Var(-5, 5);
  t.Compl2(1.0, x, 1.0, y);
  t.Minimize( t.GetModel().MakeVariable(y) );
}

TEST(NLOutputTest, Complementarity__keptAsNLComplementarity) {
  mp::Env e;
  ExprTester t(e, "cvt:compl=1");
  AddLinCompl(t);
  t.ConvertModel();
  EXPECT_EQ(1, t.Backend().NumNLCompl());
  EXPECT_EQ(0, t.Backend().NumNLCons());              // no product x*(x+y)
}

TEST(NLOutputTest, Complementarity__accNLCompl0__reformulated) {
  mp::Env e;
  ExprTester t(e, "cvt:compl=1 acc:nlcompl=0");
  AddLinCompl(t);
  t.ConvertModel();
  EXPECT_EQ(0, t.Backend().NumNLCompl());
  EXPECT_LE(1, t.Backend().NumNLCons());              // product x*(x+y)
}

/// x*y <= 5, y integer: as a QuadCon
static mp::QuadConLE MakeQC(ExprTester& t) {
  int x = t.Var(0, 4), y = t.Var(0, 3, INTEGER);
  t.Minimize( t.GetModel().MakeVariable(x) );
  return { { mp::LinTerms{}, mp::QuadTerms{ {1.0}, {x}, {y} } }, {5.0} };
}

TEST(NLOutputTest, QuadCon__keptAsNLConstraint) {
  mp::Env e;
  ExprTester t(e, "");
  auto qc = MakeQC(t);
  t.ConvertModelWith(std::move(qc));
  EXPECT_EQ(1, t.Backend().NumNLCons());
  EXPECT_EQ(0, t.NumUsed<mp::MulConstraint>());
}

TEST(NLOutputTest, QuadCon__passquadcon0__linearized) {
  mp::Env e;
  ExprTester t(e, "cvt:quadcon=0");
  auto qc = MakeQC(t);
  t.ConvertModelWith(std::move(qc));
  EXPECT_EQ(0, t.Backend().NumNLCons());
  EXPECT_EQ(1, t.NumUsed<mp::MulConstraint>());       // y expanded
}


//////// Tolerances of comparisons (cvt:pre:inteps, cvt:pre:ulps, ////////
//////// cvt:pre:cmptol): exact by default, as in release 20261029 and before    ////////

/// b==1 ==> y <= 2.9999999, y integer: by default exact, y <= 2 (as
/// AMPL evaluates it; users round such data); with cvt:pre:inteps=1e-6
/// the rhs within it of 3 is 3
TEST(CmpTolTest, IntRhsWithinInteps__snappedToInteger) {
  for (auto opt: {"", "cvt:pre:inteps=1e-6"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), y = t.Var(0, 6, INTEGER);
    AddImplLE(t, b, y, 3 - 1e-7);
    t.ConvertModel();
    ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(),
                          b, 1, y, *opt ? 3 : 2);
  }
}

/// b==1 ==> y < 3.0000001, y integer: y <= 3, exactly, by default
/// (as in release 20261029 and before); cvt:pre:inteps=1e-6 takes the rhs as 3 first,
/// giving y <= 2 (why the tolerance is opt-in)
TEST(CmpTolTest, IntStrictRhsAboveInteger__exactByDefault) {
  for (auto opt: {"", "cvt:pre:inteps=1e-6"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), y = t.Var(0, 6, INTEGER);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(LT, y, 3.0000001)) );
    t.ConvertModel();
    ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(),
                          b, 1, y, *opt ? 2 : 3);
  }
}

/// b==1 ==> y < 3.5, y integer, with cvt:pre:ineqrhs=0 (C1F-04):
/// y <= 3, not y <= 2 (offset -1 applied to 3.5)
TEST(CmpTolTest, IntStrictFractionalRhs__nextInteger) {
  for (auto opt: {"", "cvt:pre:ineqrhs=0"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), y = t.Var(0, 6, INTEGER);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(LT, y, 3.5)) );
    t.ConvertModel();
    ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(),
                          b, 1, y, 3);
  }
}

/// b==1 ==> x <= 5e-5, x in [0, 1e-4] continuous (T1F-01): kept as
/// x <= 5e-5, not rewritten as x == 0 by cvt:pre:ineq2bndeq
/// (cvt:mip:eps is not applied to non-strict comparisons)
TEST(CmpTolTest, NonStrictNearBound__notEqualityToBound) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 1e-4);
  AddImplLE(t, b, x, 5e-5);
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(),
                        b, 1, x, 5e-5);
  EXPECT_EQ(0u, t.Backend().GetIndicatorConstraintLinEQ().size());
}

/// b==1 ==> x >= 4 at x <= 3.9999995: by default decided false
/// exactly (b fixed to 0), as AMPL evaluates it; with
/// cvt:pre:cmptol=1e-6 not decided (the indicator stays, as x == ub)
TEST(CmpTolTest, DecisionWithinCmptol__undecided) {
  for (auto opt: {"", "cvt:pre:cmptol=1e-6"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), x = t.Var(0, 3.9999995);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(GE, x, 4)) );
    t.ConvertModel();
    EXPECT_EQ(*opt ? 1 : 0, t.Backend().NumIndicators()) << opt;
    if (!*opt)
      EXPECT_EQ(0.0, t.Backend().ub(b));
  }
}

/// cvt:pre:feastol no longer affects decisions (contradictory bounds
/// only): b==1 ==> x >= 4 at x <= 3.9999995 is decided false also
/// with cvt:pre:feastol=1e-5
TEST(CmpTolTest, FeastolDoesNotDecide) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:feastol=1e-5");
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 3.9999995);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(GE, x, 4)) );
  t.ConvertModel();
  EXPECT_EQ(0, t.Backend().NumIndicators());
  EXPECT_EQ(0.0, t.Backend().ub(b));
}

/// b==1 ==> y == 3.0000001, y integer: by default exact, false
/// (b fixed to 0); with cvt:pre:inteps=1e-6 the integer within it
/// (y == 3)
TEST(CmpTolTest, IntEqualityWithinInteps__snapped) {
  for (auto opt: {"", "cvt:pre:inteps=1e-6"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), y = t.Var(0, 6, INTEGER);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(EQ, y, 3.0000001)) );
    t.ConvertModel();
    if (!*opt)
      EXPECT_EQ(0.0, t.Backend().ub(b));
    else
      ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinEQ(),
                            b, 1, y, 3);
  }
}

/// y != 4 or b, y != 1 or b (T1F-04): no unary encoding above
/// cvt:uenc:maxdom (default 1e6). Above the default with the
/// default; a domain of 10001 values with maxdom 10000 and 10001,
/// so that the encoded case stays small.
TEST(CmpTolTest, UEncMaxDom__noEncodingForLargeDomain) {
  struct Case { const char* opt; double ub; int n_uenc; };
  for (auto c: {Case{"", 1e6, 0},
                Case{"cvt:uenc:maxdom=10000", 10000, 0},
                Case{"cvt:uenc:maxdom=10001", 10000, 1}}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, c.opt);
    int b = t.Var(0, 1, INTEGER), y = t.Var(0, c.ub, INTEGER);
    t.Add( t.Bin(OR, t.Cmp(NE, y, 4), t.Cmp(GE, b, 1)) );
    t.Add( t.Bin(OR, t.Cmp(NE, y, 1), t.Cmp(GE, b, 1)) );
    t.ConvertModel();
    EXPECT_EQ(c.n_uenc, t.NumUsed<mp::UnaryEncodingConstraint>())
        << c.opt;
  }
}

/// b==1 ==> not (x > 5e-5), x in [0, 8e-5] continuous (T1F-02, a3):
/// x <= 5e-5 under the literal, not x != 8e-5 (ineq2bndeq with
/// cvt:mip:eps, which made the model infeasible)
TEST(CmpTolTest, NegatedStrictNearBound__notDisequalityToBound) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 8e-5);
  auto& m = t.GetModel();
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), m.MakeNot(t.Cmp(mp::expr::GT, x, 5e-5))) );
  t.ConvertModel();
  int n_le_5e5 = 0;
  for (const auto& ind: t.Backend().GetIndicatorConstraintLinLE())
    n_le_5e5 += (1u == ind.get_constraint().size()
                 && x == ind.get_constraint().var(0)
                 && 5e-5 == ind.get_constraint().rhs());
  EXPECT_EQ(1, n_le_5e5);
  EXPECT_EQ(0u, t.Backend().GetIndicatorConstraintLinEQ().size());
}

/// b==1 ==> x == 0.1*3 (0.30000000000000004), x in [0, 0.3]
/// continuous: by default exact, the rhs stays (AMPL evaluates the
/// comparison as false at x = 0.3); with cvt:pre:ulps=16, the rhs
/// within the floating-point margin of the bound 0.3 is that bound
/// (no big-M of 5.6e-17)
TEST(CmpTolTest, EqualityNearBound__rhsSnappedToBound) {
  for (auto opt: {"", "cvt:pre:ulps=16"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), x = t.Var(0, 0.3);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(EQ, x, 0.1*3)) );
    t.ConvertModel();
    const auto& inds = t.Backend().GetIndicatorConstraintLinEQ();
    if (*opt) {
      ASSERT_EQ(1u, inds.size());
      EXPECT_EQ(0.3, inds[0].get_constraint().rhs());
    } else {                     // decided false: 0.3 < 0.1*3 exactly
      EXPECT_EQ(0.0, t.Backend().ub(b));
    }
  }
}

/// b==1 ==> x == 0.9999995, x in [0, 1]: within 1e-6 of the
/// bound 1, but not within the floating-point margin: kept (V1O-03)
TEST(CmpTolTest, EqualityWithinCmptolOfBound__notSnapped) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:ulps=16 cvt:pre:cmptol=1e-6");
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 1);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(EQ, x, 0.9999995)) );
  t.ConvertModel();
  const auto& inds = t.Backend().GetIndicatorConstraintLinEQ();
  ASSERT_EQ(1u, inds.size());
  EXPECT_EQ(0.9999995, inds[0].get_constraint().rhs());
}

/// b==1 ==> x > -5e-7, x >= 0: holds exactly, decided TRUE
/// (no indicator with the gap cvt:mip:eps; V1O-02), also with
/// the tolerances on
TEST(CmpTolTest, StrictExactlyTrue__decidedTrue) {
  for (auto opt: {"", "cvt:pre:cmptol=1e-6 cvt:pre:ulps=16"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), x = t.Var(0, 1);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(mp::expr::GT, x, -5e-7)) );
    t.ConvertModel();
    EXPECT_EQ(0, t.Backend().NumIndicators()) << opt;
    EXPECT_EQ(0, t.Backend().NumLinCons()) << opt;
  }
}

/// b==1 ==> x >= 0.001, x in [0, 1e12]: the large upper bound does not
/// widen the decision margin (V1F-01): not decided TRUE
TEST(CmpTolTest, LargeBound__marginFromConstant) {
  for (auto opt: {"", "cvt:pre:ulps=16 cvt:pre:cmptol=1e-6"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), x = t.Var(0, 1e12);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(GE, x, 0.001)) );
    t.ConvertModel();
    ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinGE(),
                          b, 1, x, 0.001);
  }
}

/// cvt:pre:all=0: exact tolerances, no rounding (V1O-08)
TEST(CmpTolTest, PreAll0__exactTolerances) {
  mp::Env e;                       // all=0 overrides the options
  Disj2IndTester t(e, kAccInd, "cvt:pre:all=0 cvt:pre:inteps=1e-6 "
                   "cvt:pre:ulps=16 cvt:pre:cmptol=1e-6");
  int b = t.Var(0, 1, INTEGER), y = t.Var(0, 6, INTEGER);
  AddImplLE(t, b, y, 3 - 1e-7);
  t.ConvertModel();
  const auto& tol = t.GetFlatCvt().tolerances();
  EXPECT_LT(tol.inteps(), 0.0);
  EXPECT_EQ(0, tol.ulps());
  EXPECT_EQ(0.0, tol.cmp_tol());
  EXPECT_FALSE(tol.CanRoundToInteger());
}

/// Output rhs of a strict comparison of a continuous body: the gap
/// cvt:mip:eps, clipped to the bound on the strict side, where the
/// output rhs is that bound exactly (not c minus a difference, which
/// can miss it by 1 ulp: 5e-5 - (5e-5 - 1e-5) < 1e-5)
TEST(CmpTolTest, StrictOutputRhs__clippedToBoundExactly) {
  struct Bnd {
    double l, u;
    double lb() const { return l; }
    double ub() const { return u; }
  };
  const double eps = 1e-4;
  EXPECT_EQ(1e-5, mp::StrictOutputRhs(5e-5, Bnd{1e-5, 1.0}, -1, eps));
  EXPECT_EQ(0.0, mp::StrictOutputRhs(5e-5, Bnd{0.0, 1.0}, -1, eps));
  EXPECT_EQ(1.0, mp::StrictOutputRhs(0.99995, Bnd{0.0, 1.0}, 1, eps));
  EXPECT_EQ(0.5 - eps, mp::StrictOutputRhs(0.5, Bnd{0.0, 1.0}, -1, eps));
  EXPECT_EQ(0.5 + eps, mp::StrictOutputRhs(0.5, Bnd{0.0, 1.0}, 1, eps));
  // no room: the strict side is empty anyway, the plain gap is kept
  EXPECT_EQ(-eps, mp::StrictOutputRhs(0.0, Bnd{0.0, 1.0}, -1, eps));
  EXPECT_EQ(1.0 + eps, mp::StrictOutputRhs(1.0, Bnd{0.0, 1.0}, 1, eps));
}

/// b==1 ==> x < 5e-5, x in [1e-5, 1]: the indicator's rhs is the
/// lower bound 1e-5 exactly (strict side within cvt:mip:eps of it)
TEST(CmpTolTest, StrictNearBound__indicatorAtBound) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd);
  int b = t.Var(0, 1, INTEGER), x = t.Var(1e-5, 1);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(LT, x, 5e-5)) );
  t.ConvertModel();
  ExpectSingleIndicator(t.Backend().GetIndicatorConstraintLinLE(),
                        b, 1, x, 1e-5);
}

/// cvt:pre:inteps from 0.5 is rejected
TEST(CmpTolTest, IntEpsHalf__rejected) {
  mp::Env e;
  EXPECT_THROW(Disj2IndTester(e, kAccInd, "cvt:pre:inteps=0.5"),
               mp::OptionError);
  mp::Env e2;
  EXPECT_NO_THROW(Disj2IndTester(e2, kAccInd, "cvt:pre:inteps=0.4"));
}

/// b==1 ==> y < 600000000 for integer y >= 600000000: decided false
/// (b = 0), also with cvt:pre:ulps=16, whose margin at 6e8 (1.9e-6)
/// exceeds cvt:pre:cmptol: integer bounds and rhs are exact
TEST(CmpTolTest, LargeIntegerExact__decided) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:ulps=16 cvt:pre:cmptol=1e-6");
  int b = t.Var(0, 1, INTEGER);
  int y = t.Var(600000000, 600000050, INTEGER);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(LT, y, 600000000)) );
  t.ConvertModel();
  EXPECT_EQ(0.0, t.Backend().ub(b));
  EXPECT_EQ(0, t.Backend().NumIndicators());
}


/// b==1 ==> x > 1e13 for x in [0, 1e13]: decided false exactly by
/// default, and with the floating-point margin of 1e13 (cvt:pre:ulps=16),
/// which exceeds cvt:pre:cmptol (W1F-01: a margin above the tolerance
/// left it to the solver, whose gap cvt:mip:eps is below the spacing
/// of doubles there)
TEST(CmpTolTest, BigRhs__decidedWithFPMargin) {
  for (auto opt: {"", "cvt:pre:ulps=16 cvt:pre:cmptol=1e-6"}) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, opt);
  int b = t.Var(0, 1, INTEGER), x = t.Var(0, 1e13);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(mp::expr::GT, x, 1e13)) );
  t.ConvertModel();
  EXPECT_EQ(0.0, t.Backend().ub(b)) << opt;
  EXPECT_EQ(0, t.Backend().NumIndicators()) << opt;
  }
}

/// b==1 ==> x >= 1000 at x <= 10 is decided false also with
/// cvt:pre:cmptol=1e-12, below the floating-point margin of 1000
/// (W1F-07; before: passed to the solver)
TEST(CmpTolTest, FarFromRhs__decidedAtSmallCmptol) {
  for (auto opt: {"", "cvt:pre:cmptol=1e-12 cvt:pre:ulps=16"}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd, opt);
    int b = t.Var(0, 1, INTEGER), x = t.Var(0, 10);
    t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(GE, x, 1000)) );
    t.ConvertModel();
    EXPECT_EQ(0.0, t.Backend().ub(b)) << opt;
    EXPECT_EQ(0, t.Backend().NumIndicators()) << opt;
  }
}

/// b==1 ==> y >= 1e15 for integer y in [1e15-2, 1e15-1]: decided
/// false, by default and with cvt:pre:ulps=16. Its margin at 1e15
/// would be 2 (capped at 0.25 now); integer bodies with an integral
/// rhs keep d = cvt:pre:cmptol anyway
TEST(CmpTolTest, HugeIntegerRhs__notDecidedByFPMargin) {
  mp::Env e;
  Disj2IndTester t(e, kAccInd, "cvt:pre:ulps=16");
  int b = t.Var(0, 1, INTEGER);
  int y = t.Var(1e15 - 2, 1e15 - 1, INTEGER);
  t.Add( t.Bin(OR, t.Cmp(NE, b, 1), t.Cmp(GE, y, 1e15)) );
  t.ConvertModel();
  EXPECT_EQ(0.0, t.Backend().ub(b));
  EXPECT_EQ(0, t.Backend().NumIndicators());
}


/// Products of abs/min results with integer factors, linearized
/// exactly (cvt:mip:intprodbits): the factors are converted for the
/// context of the product, and the product's parts keep that context.
/// Before (R1F-05): "Part of expression redefinition could be lost".
/// Builds  f(x) * y >= rhs  for integer x in [xl, xu], y in [yl, yu].
template <class Tester>
void AddProductCon(Tester& t, mp::NumericExpr fx, int y, double rhs) {
  auto& m = t.GetModel();
  t.Add( t.CmpE(GE, m.MakeBinary(mp::expr::MUL, fx, m.MakeVariable(y)),
                rhs) );
}

TEST(ProductCtxTest, AbsTimesNonnegInt__converts) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-3, 5, INTEGER), y = t.Var(0, 5, INTEGER);
  auto& m = t.GetModel();
  AddProductCon(t, m.MakeUnary(mp::expr::ABS, m.MakeVariable(x)), y, 12);
  EXPECT_NO_THROW(t.ConvertModel());
}

/// Make  kind(v, c)  for kind MIN or MAX. These are vararg kinds:
/// MakeBinary() with them builds a malformed expression
/// (checked only by a debug assertion)
template <class Tester>
mp::NumericExpr MinMax(Tester& t, mp::expr::Kind kind, int v, double c) {
  auto& m = t.GetModel();
  auto b = m.BeginIterated(kind, 2);
  b.AddArg(m.MakeVariable(v));
  b.AddArg(m.MakeNumericConstant(c));
  return m.EndIterated(b);
}

/// Both factors nonpositive, x continuous: y is expanded from its
/// upper bound, so that all terms in min(x,-1) have one sign
TEST(ProductCtxTest, MinTimesNonposInt__converts) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear, "cvt:pre:boundsbest=1");
  int x = t.Var(-5, 5), y = t.Var(-4, 0, INTEGER);
  auto mn = MinMax(t, mp::expr::MIN, x, -1.0);
  AddProductCon(t, mn, y, 6);
  EXPECT_NO_THROW(t.ConvertModel());
}

/// abs(x)^2: the power becomes a product of integer factors
TEST(ProductCtxTest, SquareOfAbs__converts) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-3, 5, INTEGER);
  auto& m = t.GetModel();
  auto sq = m.MakeBinary(mp::expr::POW,
                         m.MakeUnary(mp::expr::ABS, m.MakeVariable(x)),
                         m.MakeNumericConstant(2.0));
  t.Add( t.CmpE(GE, sq, 5) );
  EXPECT_NO_THROW(t.ConvertModel());
}

/// (-abs(x))^3 >= -8 for integer x: the cube becomes the product
/// v * v^2 of the nonpositive v = -abs(x) and the nonnegative v^2.
/// Each factor's partner keeps its sign, so the product is monotone
/// in both, and abs() keeps its one-sided context.
/// Before (W1 F-03): "Part of expression redefinition could be lost"
TEST(ProductCtxTest, OddPowerOfNonposAbs__converts) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-5, 5, INTEGER);
  auto& m = t.GetModel();
  auto v = m.MakeUnary(mp::expr::MINUS,
                       m.MakeUnary(mp::expr::ABS, m.MakeVariable(x)));
  auto cube = m.MakeBinary(mp::expr::POW, v, m.MakeNumericConstant(3.0));
  t.Minimize( m.MakeVariable(x) );
  t.Add( t.CmpE(GE, cube, -8) );
  EXPECT_NO_THROW(t.ConvertModel());
}

/// (abs(x)-3)^3 >= 2 for integer x: v = abs(x)-3 changes sign.
/// The cube is monotone in v, so abs() is converted for one direction;
/// the factor v^2 of v * v^2, which needs v in both directions,
/// takes a copy of v. Before (W1 F-03): "redefinition could be lost"
TEST(ProductCtxTest, OddPowerOfMixedAbs__converts) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-5, 5, INTEGER);
  auto& m = t.GetModel();
  auto v = m.MakeBinary(mp::expr::SUB,
                        m.MakeUnary(mp::expr::ABS, m.MakeVariable(x)),
                        m.MakeNumericConstant(3.0));
  auto cube = m.MakeBinary(mp::expr::POW, v, m.MakeNumericConstant(3.0));
  t.Minimize( m.MakeVariable(x) );
  t.Add( t.CmpE(GE, cube, 2) );
  EXPECT_NO_THROW(t.ConvertModel());
}


/// x*y <= 1 and x*z >= 0.5 linearized through squares: x^2 is needed
/// for both directions. With cvt:fullsweep=1, both rows are linearized
/// in one pass before x^2 is converted, so x^2 is approximated once for
/// both directions. With cvt:fullsweep=0 (the order before), x^2 is
/// converted for the first row's direction before the second row is
/// linearized, and the second product squares a copy of x.
template <int fullsweep>
void TwoProductsOppositeSenses(int& n_late, int& n_pow) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear,        // products as before
                   fullsweep
                   ? "cvt:fullsweep=1 cvt:mip:mulflat=0 cvt:mip:prodsq=0"
                   : "cvt:fullsweep=0 cvt:mip:mulflat=0 cvt:mip:prodsq=0");
  int x = t.Var(0, 2), y = t.Var(0, 2), z = t.Var(0, 2);
  t.Add( t.CmpE(LE, t.BinN(mp::expr::MUL, x, y), 1) );
  t.Add( t.CmpE(GE, t.BinN(mp::expr::MUL, x, z), 0.5) );
  t.Minimize( t.GetModel().MakeVariable(x) );
  t.ConvertModel();
  n_late = t.GetFlatCvt().GetNumLateContexts();
  n_pow = t.NumUsed<mp::PowConstExpConstraint>();
}

TEST(ConvLoopTest, FullSweep__squareSharedByOppositeRows) {
  int n_late1, n_pow1, n_late0, n_pow0;
  TwoProductsOppositeSenses<1>(n_late1, n_pow1);
  TwoProductsOppositeSenses<0>(n_late0, n_pow0);
  EXPECT_EQ(0, n_late1);
  EXPECT_LT(0, n_late0);            // the test detects the old order
  EXPECT_LT(n_pow1, n_pow0);        // fewer squares without the copy
}


/// Results of conversion with cvt:mip:mulflat=0/1
struct MulFlatResult {
  int n_late, n_pow, n_mul, n_ifthen, n_rows, n_vars;
};

/// Convert a model built by \a build with cvt:mip:mulflat=\a mulflat.
/// With cvt:mip:prodsq=0 unless \a opts say otherwise: products use
/// the squares of their factors, shared with other uses (the subject
/// of these tests).
template <class Build>
MulFlatResult ConvertMulFlat(int mulflat, Build build,
                             const char* opts="cvt:mip:prodsq=0") {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear,
                   ("cvt:mip:mulflat=" + std::to_string(mulflat)
                    + ' ' + opts).c_str());
  build(t);
  t.ConvertModel();
  return { t.GetFlatCvt().GetNumLateContexts(),
           t.NumUsed<mp::PowConstExpConstraint>(),
           t.NumUsed<mp::MulConstraint>(),
           t.NumUsed<mp::IfThenConstraint>(),
           t.Backend().NumLinCons(), t.Backend().NumVars() };
}

/// x*y + x^2  for variables x, y
mp::NumericExpr ProdPlusSquare(Disj2IndTester& t, int x, int y) {
  auto& m = t.GetModel();
  return m.MakeBinary(mp::expr::ADD, t.BinN(mp::expr::MUL, x, y),
                      m.MakeBinary(mp::expr::POW, m.MakeVariable(x),
                                   m.MakeNumericConstant(2.0)));
}

/// x*y + x^2 <= 1, an algebraic constraint (as from an NL file).
/// The user's x^2 is bounded from above; the product, linearized
/// as ((x+y)^2-x^2-y^2)/2, needs x^2 bounded from below.
/// With cvt:mip:mulflat=1, the product is r = x*y at flattening,
/// and x^2 gets both contexts before it is converted. With 0 (the
/// behavior before), the quadratic row is linearized after x^2 was
/// converted for one direction, so the product squares a copy of x.
TEST(MulFlatTest, ProductAndSquareInRow__noLateContext) {
  auto build = [](Disj2IndTester& t) {
    int x = t.Var(-2, 2), y = t.Var(-2, 2);
    t.AddAlg(ProdPlusSquare(t, x, y), -INFINITY, 1);
    t.Minimize( t.GetModel().MakeVariable(x) );
  };
  auto r1 = ConvertMulFlat(1, build), r0 = ConvertMulFlat(0, build);
  EXPECT_EQ(0, r1.n_late);
  EXPECT_EQ(1, r1.n_mul);
  EXPECT_LT(0, r0.n_late);           // the test detects the old order
  EXPECT_EQ(0, r0.n_mul);
  EXPECT_EQ(3, r1.n_pow);            // x^2, y^2, (x+y)^2
  EXPECT_LT(r1.n_pow, r0.n_pow);     // and the copy's square
}

/// The same terms in a quadratic objective not passed to the solver
/// (cvt:quadobj=0 is the default for this backend)
TEST(MulFlatTest, ProductAndSquareInObjective__noLateContext) {
  auto build = [](Disj2IndTester& t) {
    int x = t.Var(-2, 2), y = t.Var(-2, 2);
    t.Minimize( ProdPlusSquare(t, x, y) );
  };
  auto r1 = ConvertMulFlat(1, build), r0 = ConvertMulFlat(0, build);
  EXPECT_EQ(0, r1.n_late);
  EXPECT_EQ(1, r1.n_mul);
  EXPECT_LT(0, r0.n_late);
}

/// b*x + x*x >= -3 for a binary b: b*x is an if-then as before,
/// x*x is the square x^2; no product remains
TEST(MulFlatTest, BinaryFactorAndSelfProduct) {
  auto build = [](Disj2IndTester& t) {
    int b = t.Var(0, 1, INTEGER), x = t.Var(-2, 2);
    auto& m = t.GetModel();
    t.AddAlg(m.MakeBinary(mp::expr::ADD, t.BinN(mp::expr::MUL, b, x),
                          t.BinN(mp::expr::MUL, x, x)), -3, INFINITY);
    t.Minimize( m.MakeVariable(x) );
  };
  auto r1 = ConvertMulFlat(1, build);
  EXPECT_EQ(0, r1.n_late);
  EXPECT_EQ(0, r1.n_mul);
  EXPECT_EQ(1, r1.n_ifthen);
  EXPECT_EQ(1, r1.n_pow);
}


/// abs(x*y - 1) + x^2 <= 2: the product is nested.
/// With cvt:mip:mulflat bit 2, it is r = x*y at flattening;
/// without, a quadratic functional constraint linearized
/// after the user's x^2 was converted for one direction.
TEST(MulFlatTest, NestedProduct__noLateContext) {
  auto build = [](Disj2IndTester& t) {
    int x = t.Var(-2, 2), y = t.Var(-2, 2);
    auto& m = t.GetModel();
    auto abs = m.MakeUnary(mp::expr::ABS,
        m.MakeBinary(mp::expr::SUB, t.BinN(mp::expr::MUL, x, y),
                     m.MakeNumericConstant(1.0)));
    t.AddAlg(m.MakeBinary(mp::expr::ADD, abs,
                          m.MakeBinary(mp::expr::POW, m.MakeVariable(x),
                                       m.MakeNumericConstant(2.0))),
             -INFINITY, 2);
    t.Minimize( m.MakeVariable(x) );
  };
  auto r3 = ConvertMulFlat(3, build), r1 = ConvertMulFlat(1, build);
  EXPECT_EQ(0, r3.n_late);
  EXPECT_EQ(1, r3.n_mul);
  EXPECT_LT(0, r1.n_late);           // the test detects bit 2
}

/// 1/(x*y) <= 2 for x, y >= 1 without upper bounds: the divisor
/// r = x*y (cvt:mip:mulflat bit 2) is >= 1 by the product of the
/// bounds, as for the quadratic expression with cvt:mip:mulflat=0.
/// Before, MulConstraint got bounds only from finite factor bounds:
/// the divisor's domain contained 0, and its conversion failed
/// ("Set bounds on variables participating in logical expressions").
TEST(MulFlatTest, DivisorProductHalfBounded__converts) {
  for (int mulflat: {0, 15}) {
    mp::Env e;
    Disj2IndTester t(e, kAccLinear,
                     ("cvt:mip:mulflat=" + std::to_string(mulflat)).c_str());
    int x = t.Var(1, INFINITY), y = t.Var(1, INFINITY);
    auto& m = t.GetModel();
    t.AddAlg(m.MakeBinary(mp::expr::DIV, m.MakeNumericConstant(1.0),
                          t.BinN(mp::expr::MUL, x, y)), -INFINITY, 2);
    t.Minimize( m.MakeVariable(x) );
    EXPECT_NO_THROW(t.ConvertModel()) << "cvt:mip:mulflat=" << mulflat;
  }
}

/// x*y >= -1 (a row) and  b==0 || x*y <= -2  for integer x, y:
/// the row's product r = x*y is converted for its direction
/// (binary expansion) before the disjunction's quadratic
/// constraint is linearized and needs x*y in the other direction.
/// The product is then expanded on its own, counted as a late
/// context. Before, MulConverter_MIP returned the mixed context,
/// and the new direction was dropped silently.
/// cvt:mip:mulflat=9 (without bit 2), so that the disjunction's
/// product stays quadratic until conversion; with bit 2, both
/// products are the same r = x*y at flattening, with both contexts.
TEST(MulFlatTest, ConvertedMulInOtherDirection__lateContextCounted) {
  auto build = [](Disj2IndTester& t) {
    int x = t.Var(-2, 2, INTEGER), y = t.Var(-2, 2, INTEGER);
    int b = t.Var(0, 1, INTEGER);
    auto& m = t.GetModel();
    t.AddAlg(t.BinN(mp::expr::MUL, x, y), -1, INFINITY);
    t.Add( t.Bin(mp::expr::OR, t.Cmp(mp::expr::EQ, b, 0),
                 t.CmpE(LE, t.BinN(mp::expr::MUL, x, y), -2)) );
    t.Minimize( m.MakeUnary(mp::expr::MINUS, m.MakeVariable(b)) );
  };
  auto r9 = ConvertMulFlat(9, build), r15 = ConvertMulFlat(15, build);
  EXPECT_LT(0, r9.n_late);
  EXPECT_EQ(0, r15.n_late);
  EXPECT_EQ(1, r15.n_mul);
}


/// x*y + x^2 <= 1 with cvt:mip:prodsq=1:
/// x*y = ((x+y)^2-(x-y)^2)/4 shares no square with the user's x^2,
/// which stays one-sided (bounded from above); no late context also
/// with the products linearized late (cvt:mip:mulflat=0). With 0,
/// ((x+y)^2-x^2-y^2)/2 needs x^2 from below too: with mulflat=0,
/// a copy of x and its square (late context, more rows).
/// (With mulflat=15 and prodsq=0, x^2 is shared two-sided; that
/// model is not larger here, as x+y and x-y have wider domains.)
TEST(ProdSquaresTest, ProductAndSquareInRow__noSharedSquare) {
  auto build = [](Disj2IndTester& t) {
    int x = t.Var(-2, 2), y = t.Var(-2, 2);
    t.AddAlg(ProdPlusSquare(t, x, y), -INFINITY, 1);
    t.Minimize( t.GetModel().MakeVariable(x) );
  };
  for (int mulflat: {0, 15}) {
    auto r1 = ConvertMulFlat(mulflat, build, "cvt:mip:prodsq=1");
    auto r0 = ConvertMulFlat(mulflat, build, "cvt:mip:prodsq=0");
    EXPECT_EQ(0, r1.n_late) << mulflat;
    EXPECT_EQ(3, r1.n_pow) << mulflat;     // x^2, (x+y)^2, (x-y)^2
    if (!mulflat) {                        // the old representation:
      EXPECT_LT(0, r0.n_late);             // copy of x, its square
      EXPECT_LT(r1.n_pow, r0.n_pow);
      EXPECT_LT(r1.n_rows, r0.n_rows);
    }
  }
}


/// A context decided by the sign of best-known bounds submits
/// these bounds, whatever cvt:pre:boundsbest says (R1F-04).
/// Each model has a result variable whose sign is known only from
/// its best-known bounds: max(x, 1) >= 1, min(x, -1) <= -1.

/// Number of submitted variables with bounds exactly [lb, ub]
int NumVarsWithBounds(Disj2IndTester& t, double lb, double ub) {
  int n = 0;
  for (int v = t.Backend().NumVars(); v--; )
    n += t.Backend().lb(v) == lb && t.Backend().ub(v) == ub;
  return n;
}

/// Submitted bounds and types of all variables, for failure messages
std::string DumpVarBounds(Disj2IndTester& t) {
  std::string r;
  for (int v = 0; v < t.Backend().NumVars(); ++v)
    r += std::to_string(v) + ": [" + std::to_string(t.Backend().lb(v))
        + ", " + std::to_string(t.Backend().ub(v)) + "]"
        + (INTEGER == t.Backend().type(v) ? " int\n" : "\n");
  return r;
}

/// max(x,1) * max(y,1) >= 12 for integer x, y in [-3, 5]:
/// both factors are >= 1 by best-known bounds only, and the product
/// is monotone in each of them, so max() is converted one-sidedly.
/// The results of max() are submitted with their bounds [1, 5].
TEST(SubmBoundsCtxTest, ProductOfMax__submitsFactorBounds) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);           // default boundsbest=0
  int x = t.Var(-3, 5, INTEGER), y = t.Var(-3, 5, INTEGER);
  auto& m = t.GetModel();
  auto mx = MinMax(t, mp::expr::MAX, x, 1.0);
  auto my = MinMax(t, mp::expr::MAX, y, 1.0);
  t.Minimize( m.MakeBinary(mp::expr::ADD, m.MakeVariable(x),
                           m.MakeVariable(y)) );
  t.Add( t.CmpE(GE, m.MakeBinary(mp::expr::MUL, mx, my), 12) );
  t.ConvertModel();
  EXPECT_EQ(2, NumVarsWithBounds(t, 1.0, 5.0))    // before: 0 (free)
      << DumpVarBounds(t);
}

/// min(x,-1)^2 >= 5 for integer x in [-5, 5]: the square decreases in
/// its argument, which is <= -1 by its best-known bound only.
/// The result of min() is submitted with its bounds [-5, -1].
TEST(SubmBoundsCtxTest, SquareOfMin__submitsArgumentBounds) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-5, 5, INTEGER);
  auto& m = t.GetModel();
  auto mn = MinMax(t, mp::expr::MIN, x, -1.0);
  auto sq = m.MakeBinary(mp::expr::POW, mn, m.MakeNumericConstant(2.0));
  t.Minimize( m.MakeVariable(x) );
  t.Add( t.CmpE(GE, sq, 5) );
  t.ConvertModel();
  EXPECT_EQ(1, NumVarsWithBounds(t, -5.0, -1.0))   // before: 0 (free)
      << DumpVarBounds(t);
}

/// Defined variable a = max(x,1) + max(y,1) (x, y, z in [-3, 3]):
/// a * max(z,1) >= 4,  a + z <= 10,  a + y <= 10.
/// The product needs a >= 0, so a's best-known bounds [2, 6] are
/// required; they follow from max(.,1) >= 1, which holds by
/// best-known bounds only. a is then inlined into all its uses
/// (cvt:pre:unnest), so the requirement goes to the max() results
/// (InlineVar() -> PushBestBoundsReqDown()): they are submitted with
/// [1, 3], as is max(z,1). Fails without the push at inlining:
/// only max(z,1) keeps [1, 3].
TEST(SubmBoundsCtxTest, InlinedRequiredDefVar__argBoundsSubmitted) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-3, 3), y = t.Var(-3, 3), z = t.Var(-3, 3);
  auto& m = t.GetModel();
  m.AddCommonExpr(m.MakeBinary(mp::expr::ADD,
                               MinMax(t, mp::expr::MAX, x, 1.0),
                               MinMax(t, mp::expr::MAX, y, 1.0)))
      .set_position(0);
  auto a = [&m]() { return m.MakeCommonExpr(0); };
  t.Minimize( m.MakeBinary(mp::expr::ADD, m.MakeVariable(x),
                m.MakeBinary(mp::expr::ADD, m.MakeVariable(y),
                             m.MakeVariable(z))) );
  t.Add( t.CmpE(GE, m.MakeBinary(mp::expr::MUL, a(),
                                 MinMax(t, mp::expr::MAX, z, 1.0)), 4) );
  t.Add( t.CmpE(LE, m.MakeBinary(mp::expr::ADD, a(),
                                 m.MakeVariable(z)), 10) );
  t.Add( t.CmpE(LE, m.MakeBinary(mp::expr::ADD, a(),
                                 m.MakeVariable(y)), 10) );
  t.ConvertModel();
  EXPECT_EQ(3, NumVarsWithBounds(t, 1.0, 3.0)) << DumpVarBounds(t);
  EXPECT_EQ(0, t.GetFlatCvt().GetNumRequiredBoundsLost());
}

/// Submitted variables with bounds [lb, ub] of an ExprTester model
int ExprVarsWithBounds(ExprTester& t, double lb, double ub) {
  int n = 0;
  for (int v = t.Backend().NumVars(); v--; )
    n += t.Backend().lb(v) == lb && t.Backend().ub(v) == ub;
  return n;
}

/// Submitted bounds of an ExprTester model, for failure messages
std::string ExprDumpBounds(ExprTester& t) {
  std::string r;
  for (int v = 0; v < t.Backend().NumVars(); ++v)
    r += std::to_string(v) + ": [" + std::to_string(t.Backend().lb(v))
        + ", " + std::to_string(t.Backend().ub(v)) + "]\n";
  return r;
}

/// log(max(x,1)) * log(max(y,1)) >= 0.5 for x, y in [-3, 3] with an
/// expression-accepting solver: the product needs the factors >= 0.
/// The log results become expressions; their bounds follow from
/// max(.,1) >= 1, which holds by best-known bounds only (max() is
/// converted one-sidedly). So the max() results are submitted with
/// [1, 3]. Before, they were free and the bound was lost (wrong
/// optimum on SCIP, MP2NL). Fails if the requirement is not passed
/// to the arguments of the eliminated factors.
TEST(SubmBoundsCtxTest, ProductOfLogMax__exprSolver__argBoundsSubmitted) {
  mp::Env e;
  ExprTester t(e, "cvt:pre:boundsbest=0 acc:max=0");
  int x = t.Var(-3, 3), y = t.Var(-3, 3);
  auto& m = t.GetModel();
  auto lx = m.MakeUnary(mp::expr::LOG, MinMax(t, mp::expr::MAX, x, 1.0));
  auto ly = m.MakeUnary(mp::expr::LOG, MinMax(t, mp::expr::MAX, y, 1.0));
  t.Minimize( m.MakeBinary(mp::expr::ADD, m.MakeVariable(x),
                           m.MakeVariable(y)) );
  t.Add( t.CmpE(GE, m.MakeBinary(mp::expr::MUL, lx, ly), 0.5) );
  t.ConvertModel();
  EXPECT_EQ(2, ExprVarsWithBounds(t, 1.0, 3.0))   // before: 0 (free)
      << ExprDumpBounds(t);
}

/// As ProductOfLogMax__exprSolver__argBoundsSubmitted with max() of
/// three arguments, log(max(x,y,1)) * log(max(z,1)) >= 0.5: all
/// arguments of an eliminated factor get their bounds submitted.
TEST(SubmBoundsCtxTest, ProductOfLogMax3__exprSolver__argBoundsSubmitted) {
  mp::Env e;
  ExprTester t(e, "cvt:pre:boundsbest=0 acc:max=0");
  int x = t.Var(-3, 3), y = t.Var(-3, 3), z = t.Var(-3, 3);
  auto& m = t.GetModel();
  auto b = m.BeginIterated(mp::expr::MAX, 3);
  b.AddArg(m.MakeVariable(x));
  b.AddArg(m.MakeVariable(y));
  b.AddArg(m.MakeNumericConstant(1.0));
  auto lxy = m.MakeUnary(mp::expr::LOG, m.EndIterated(b));
  auto lz = m.MakeUnary(mp::expr::LOG, MinMax(t, mp::expr::MAX, z, 1.0));
  t.Minimize( m.MakeBinary(mp::expr::ADD, m.MakeVariable(x),
                m.MakeBinary(mp::expr::ADD, m.MakeVariable(y),
                             m.MakeVariable(z))) );
  t.Add( t.CmpE(GE, m.MakeBinary(mp::expr::MUL, lxy, lz), 0.5) );
  t.ConvertModel();
  EXPECT_EQ(2, ExprVarsWithBounds(t, 1.0, 3.0))   // before: 0 (free)
      << ExprDumpBounds(t);
}

/// x^3 for variable \a x
mp::NumericExpr Cube(ExprTester& t, int x) {
  auto& m = t.GetModel();
  return m.MakeBinary(mp::expr::POW, m.MakeVariable(x),
                      m.MakeNumericConstant(3.0));
}

/// max(e, 1)^3
mp::NumericExpr CubeOfMax1(ExprTester& t, mp::NumericExpr e) {
  auto& m = t.GetModel();
  auto b = m.BeginIterated(mp::expr::MAX, 2);
  b.AddArg(e);
  b.AddArg(m.MakeNumericConstant(1.0));
  return m.MakeBinary(mp::expr::POW, m.EndIterated(b),
                      m.MakeNumericConstant(3.0));
}

/// Result variable of the item x^3 (\a x a variable)
int CubeResultVar(ExprTester& t, int x) {
  for (int i = t.NumUsed<mp::PowConstExpConstraint>(); i--; ) {
    const auto& pw = t.GetItem<mp::PowConstExpConstraint>(i);
    if (x == pw.GetArguments()[0] && 3.0 == pw.GetParameters()[0])
      return pw.GetResultVar();
  }
  return -1;
}

/// log(x^3) >= -5;  max(x^3,1)^3 * max(y,1)^3 >= 12  (x, y in [-3, 3])
/// with max() and x^3 accepted as expressions and shared ones
/// allowed as expressions (cvt:expr:nlassign: as MP2NL for SCIP).
/// The product needs its factors >= 0, so the cubes of max() are
/// required; they and the max() results become expressions, and the
/// requirement reaches x^3. That one was marked as an expression
/// before it was required, but its best-known bounds [0, 27] (from
/// the log argument) are stronger than its expression's [-27, 27]:
/// it becomes a variable again (RequireBoundsOfEliminatedArg() ->
/// MarkAsResultVar()) with [0, 27] submitted. Fails if x^3 is left
/// an expression and the requirement is pushed on to x instead.
TEST(SubmBoundsCtxTest, CubeUnderLogAndMax__exprSolver__becomesVarAgain) {
  mp::Env e;
  ExprTester t(e, "cvt:pre:boundsbest=0 cvt:expr:nlassign=1000");
  int x = t.Var(-3, 3), y = t.Var(-3, 3);
  auto& m = t.GetModel();
  t.Minimize( m.MakeBinary(mp::expr::ADD, m.MakeVariable(x),
                           m.MakeVariable(y)) );
  t.Add( t.CmpE(GE, m.MakeUnary(mp::expr::LOG, Cube(t, x)), -5) );
  auto py = CubeOfMax1(t, m.MakeVariable(y));
  t.Add( t.CmpE(GE, m.MakeBinary(mp::expr::MUL,
                                 CubeOfMax1(t, Cube(t, x)), py), 12) );
  t.ConvertModel();
  int x3 = CubeResultVar(t, x);
  ASSERT_LE(0, x3);
  EXPECT_TRUE(t.IsProperVar(x3));
  EXPECT_EQ(0.0, t.Backend().lb(x3)) << ExprDumpBounds(t);
  EXPECT_EQ(27.0, t.Backend().ub(x3)) << ExprDumpBounds(t);
  EXPECT_EQ(0, t.GetFlatCvt().GetNumRequiredBoundsLost());
}

/// NL output (quadratics passed as NL expressions, as MP2NL does)
/// with pow() not accepted (acc:powconstexp=0, as MP2NL's configs
/// for gurobiasl, cplexasl, xpressasl): x^2 + y <= 4 is quadratized,
/// not approximated piecewise-linearly through a power; cvt:quadcon=0
/// restores the approximation.
int NumPowConstExp(const char* opts) {
  mp::Env e;
  ExprTester t(e, opts);
  int x = t.Var(-3, 3), y = t.Var(0, 10);
  auto& m = t.GetModel();
  auto sq = m.MakeBinary(mp::expr::POW, m.MakeVariable(x),
                         m.MakeNumericConstant(2.0));
  t.Minimize( m.MakeVariable(y) );
  t.Add( t.CmpE(LE, m.MakeBinary(mp::expr::ADD, sq, m.MakeVariable(y)), 4) );
  t.ConvertModel();
  return t.template NumUsed<mp::PowConstExpConstraint>();
}

TEST(QuadAsNLTest, SquareWithPowNotAccepted__quadratized) {
  EXPECT_EQ(0, NumPowConstExp("acc:powconstexp=0"));
  EXPECT_EQ(1, NumPowConstExp("acc:powconstexp=0 cvt:quadcon=0"));
}

/// Mixed context: x^2 == 4 for x = max(...) needs both sides of max(),
/// so no bound is required, and with boundsbest=0 none is submitted.
TEST(SubmBoundsCtxTest, MixedContext__noBoundRequired) {
  mp::Env e;
  Disj2IndTester t(e, kAccLinear);
  int x = t.Var(-3, 5, INTEGER);
  auto& m = t.GetModel();
  auto mx = MinMax(t, mp::expr::MAX, x, 1.0);
  auto sq = m.MakeBinary(mp::expr::POW, mx, m.MakeNumericConstant(2.0));
  t.Minimize( m.MakeVariable(x) );
  t.Add( t.CmpE(EQ, sq, 4) );
  t.ConvertModel();
  EXPECT_EQ(0, NumVarsWithBounds(t, 1.0, 5.0)) << DumpVarBounds(t);
}


/// Wide disjunction and reified conjunction of comparisons: the
/// parent of each member is validated by its recorded argument
/// position, without scanning the parent's arguments.
/// Before, every validation scanned them: quadratic conversion time.
TEST(Disj2IndTest, WideChains__parentsValidatedWithoutScans) {
  const int n = 2000;
  for (auto kind: {mp::expr::EXISTS, mp::expr::FORALL}) {
    mp::Env e;
    Disj2IndTester t(e, kAccInd);
    std::vector<int> x;
    for (int i=0; i<n; ++i)
      x.push_back(t.Var(0, 10));
    int z = t.Var(0, 1, INTEGER);
    auto& m = t.GetModel();
    auto bld = m.BeginIteratedLogical(kind, n);
    for (int i=0; i<n; ++i)
      bld.AddArg( t.Cmp(mp::expr::EXISTS==kind ? GE : LE,
                        x[i], 5.0 + i / double(n)) );
    auto chain = m.EndIteratedLogical(bld);
    if (mp::expr::EXISTS==kind)                     // root disjunction
      t.Add( chain );
    else                                // z==1 <==> forall: mixed context
      t.Add( t.Bin(mp::expr::IFF, t.Cmp(EQ, z, 1), chain) );
    t.ConvertModel();
    const auto& cvt = t.GetFlatCvt();
    EXPECT_GE(cvt.NumParentChecks(), n) << kind;
    EXPECT_EQ(0, cvt.NumParentScans()) << kind;
  }
}
