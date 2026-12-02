# -------------------------------------------------------------
# chk_condlin_eps_01.mod
# b <==> x >= 5 with b forced to 0: the solver keeps x below 5
# by the gap cvt:mip:eps. With cvt:mip:eps=1e-7, x = 4.9999999
# and b = 0 is correct: the solution check accepts b = 0 for a
# comparison within sol:chk:logtol (default 1e-6) of its
# boundary, as it accepts b = 1 there.
# -------------------------------------------------------------
var x >= 0, <= 10;
var b binary;

maximize Obj: x;

s.t. Def: b = 1 <==> x >= 5;
s.t. Off: b <= 0;
