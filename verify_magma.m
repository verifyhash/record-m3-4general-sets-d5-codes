// Independent Magma verification script for Release 156
// Explicit 4-General Sets in PG(6, 5), PG(4, 9), and PG(4, 7) and Distance-5 Linear Codes

// === PG(6, 5) : [46, 39, 5]_5 (Dual OA(5^7, 46, 5, 4)) ===
F_5 := GF(5);
H_pg6_5_n46 := Matrix(F_5, 7, 46, [
  0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4,
  0, 0, 1, 1, 0, 1, 3, 4, 1, 2, 2, 2, 3, 3, 4, 4, 4, 0, 1, 1, 1, 2, 2, 3, 0, 1, 1, 1, 1, 2, 2, 4, 0, 1, 1, 3, 3, 3, 3, 4, 4, 1, 1, 2, 3, 3,
  0, 0, 2, 3, 2, 4, 3, 2, 3, 1, 1, 2, 0, 2, 0, 1, 4, 3, 2, 2, 3, 2, 4, 0, 2, 1, 1, 2, 3, 1, 3, 3, 4, 1, 3, 2, 3, 3, 4, 3, 3, 1, 4, 1, 1, 4,
  0, 0, 1, 1, 1, 3, 2, 3, 1, 0, 3, 4, 4, 0, 3, 2, 0, 0, 1, 3, 4, 3, 0, 2, 0, 2, 4, 4, 3, 2, 4, 3, 0, 4, 2, 0, 0, 2, 1, 1, 4, 3, 3, 0, 1, 1,
  1, 1, 2, 3, 4, 3, 4, 3, 1, 1, 3, 2, 3, 4, 3, 3, 3, 3, 1, 4, 4, 4, 1, 1, 3, 3, 4, 3, 2, 2, 1, 1, 1, 2, 3, 1, 2, 2, 1, 1, 4, 3, 3, 4, 1, 2,
  0, 2, 1, 3, 3, 0, 3, 0, 0, 0, 3, 1, 4, 2, 3, 1, 1, 4, 3, 2, 3, 2, 1, 0, 1, 1, 0, 3, 0, 2, 1, 0, 1, 1, 1, 0, 1, 2, 0, 1, 4, 0, 1, 2, 2, 4
]);
C_pg6_5_n46 := Dual(LinearCode(H_pg6_5_n46));
assert Length(C_pg6_5_n46) eq 46;
assert Dimension(C_pg6_5_n46) eq 39;
d_pg6_5_n46 := MinimumDistance(C_pg6_5_n46);
printf "[MAGMA] PG(6, 5) -> [%o, %o, %o]_5\n", Length(C_pg6_5_n46), Dimension(C_pg6_5_n46), d_pg6_5_n46;
assert d_pg6_5_n46 eq 5;
Cs_pg6_5_n46_45 := ShortenCode(C_pg6_5_n46, {46..46});
assert Length(Cs_pg6_5_n46_45) eq 45 and Dimension(Cs_pg6_5_n46_45) eq 38;
assert MinimumDistance(Cs_pg6_5_n46_45) eq 5;

// === PG(4, 9) : [21, 16, 5]_9 (Dual OA(9^5, 21, 9, 4)) ===
P3<x> := PolynomialRing(GF(3));
F_9<w> := ext<GF(3) | x^2 + x + 2>;
H_pg4_9_n21 := Matrix(F_9, 5, 21, [
  0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  0, 1, 1, 1, 0, 1, 2, 2, 2, 1+w, 1+w, 2+w, 2+w, 2+w, 2*w, 2*w, 1+2*w, 1+2*w, 1+2*w, 2+2*w, 2+2*w,
  1, 2, 2+w, 2+2*w, w, 1, w, 1+w, 2+w, 1+w, 1+2*w, 2, 2+w, 2+2*w, 1, w, w, 1+w, 2+w, 1+w, 2+2*w,
  1+w, 1+2*w, w, 2+w, 1+2*w, 2*w, 2*w, 2+w, 1+w, 2, 2, 2+2*w, w, 1+w, w, 2*w, 1+w, w, 2+2*w, w, w,
  1, 2+2*w, 1, 0, 2+2*w, 2+w, 2+w, 2*w, 0, 2*w, 2+2*w, 1+2*w, 1, 0, 1+2*w, 2, 0, 0, 1+2*w, 0, 0
]);
C_pg4_9_n21 := Dual(LinearCode(H_pg4_9_n21));
assert Length(C_pg4_9_n21) eq 21;
assert Dimension(C_pg4_9_n21) eq 16;
d_pg4_9_n21 := MinimumDistance(C_pg4_9_n21);
printf "[MAGMA] PG(4, 9) -> [%o, %o, %o]_9\n", Length(C_pg4_9_n21), Dimension(C_pg4_9_n21), d_pg4_9_n21;
assert d_pg4_9_n21 eq 5;

// === PG(4, 7) : [20, 15, 5]_7 (Dual OA(7^5, 20, 7, 4)) ===
F_7 := GF(7);
H_pg4_7_n20 := Matrix(F_7, 5, 20, [
  0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  0, 1, 1, 0, 1, 1, 1, 1, 2, 2, 3, 3, 3, 4, 5, 5, 5, 6, 6, 6,
  1, 0, 3, 5, 4, 4, 4, 5, 2, 5, 1, 3, 6, 2, 1, 4, 6, 0, 1, 5,
  4, 5, 4, 3, 0, 4, 6, 1, 4, 0, 0, 2, 6, 5, 0, 2, 5, 4, 3, 4,
  6, 0, 3, 1, 4, 5, 6, 3, 1, 1, 3, 4, 6, 1, 0, 0, 5, 0, 6, 0
]);
C_pg4_7_n20 := Dual(LinearCode(H_pg4_7_n20));
assert Length(C_pg4_7_n20) eq 20;
assert Dimension(C_pg4_7_n20) eq 15;
d_pg4_7_n20 := MinimumDistance(C_pg4_7_n20);
printf "[MAGMA] PG(4, 7) -> [%o, %o, %o]_7\n", Length(C_pg4_7_n20), Dimension(C_pg4_7_n20), d_pg4_7_n20;
assert d_pg4_7_n20 eq 5;
Cs_pg4_7_n20_19 := ShortenCode(C_pg4_7_n20, {20..20});
assert Length(Cs_pg4_7_n20_19) eq 19 and Dimension(Cs_pg4_7_n20_19) eq 14;
assert MinimumDistance(Cs_pg4_7_n20_19) eq 5;

print "ALL MAGMA VERIFICATIONS PASSED.";
