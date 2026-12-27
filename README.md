# 5-nets of order 4p that violate Moorhouse's original rank conjecture, for every prime p ≥ 5

**Theorem 1.** Let p ≥ 5 be a prime and n = 4p. There is a 5-net 𝒩 of order n, with a dihedral group of n central translations, such that

- rank_p 𝒩 = 5n − 8;
- one 4-subnet 𝒩′ has rank_p 𝒩′ = 4n − 3, and the other four have rank 4n − 5.

So rank_p 𝒩 − rank_p 𝒩′ = n − 5 < n − 4 = n − k + 1 for k = 5.

**Theorem 2.** 𝒩 has no transversal (no set of n points that meets every line once). So 𝒩 does not extend to a 6-net, and it does not lie in an affine plane.

**More generally** (§6): for every odd k ≥ 5 the conjecture fails for k-nets, at the orders 2^m p with 2^m ≥ k − 1 and p ≥ k − 1. For the orders 8p, 16p, … (p ≥ 5) there are violating 5-nets that do extend: a 6-net of order 40 and a 9-net of order 88 contain 5-nets that violate the inequality. We do not know whether one of these nets lies in an affine plane.

## Which conjecture is refuted, and which is not

| form | source | effect of Theorem 1 |
|---|---|---|
| Any k-net N_k of order n, any (k − 1)-subnet N_{k−1}, any prime p with p² ∤ n: rank_p N_k − rank_p N_{k−1} ≥ n − k + 1 | [M91a, Conjecture 1.1], [M91b, Conjecture 1]; for p ∥ n [M93, Main Conjecture] | **False for every prime p ≥ 5**, at n = 4p, k = 5, and at every order n = 2^m p, m ≥ 2 (§6). It was known to be false for p = 2, n = 10, k = 4 (Howard–Myrvold) |
| The same for nets of prime order n = p | [M06, Conjecture 1.2], [M10, Conjecture 1.3] | Not affected |
| The same for nets completable to an affine plane, p ∥ n | revised conjecture, [HM-page], December 2009 | Not affected. 𝒩 does not lie in an affine plane (Theorem 2); for the nets of §6 we do not know whether they do |

rank_p is the rank over F_p of the point–line incidence matrix. A k-net of order n has n² points and k parallel classes of n lines each; every line has n points, and lines of different classes meet in exactly one point. The conjecture has no restriction on k. The 1991 paper says explicitly that it is posed for any net, "regardless of whether N is completable to an affine plane", and that extendability is not relevant to it. Since n = 4p and p is odd, p ∥ n. So 𝒩 satisfies every assumption of the original form.

The weaker bound obtained by adding up the conjectured inequalities, rank_p 𝒩 ≥ kn − k(k − 1)/2, holds for 𝒩 (8 ≤ 10). It also holds for the Howard–Myrvold net, with equality (6 = 6). Only the step from 𝒩′ to 𝒩 fails. The case p = 3 stays open here.

**Relation to known counterexamples.** The counterexamples we found in the literature all have order 10, with p = 2 and k = 4. The first is due to Howard and Myrvold (2010); Moorhouse's page (December 2009) and his slides of September 2010 call it the first known counterexample. Delisle (thesis, 2010) enumerated the pairs of orthogonal Latin squares of order 10 of dimension at most 35 and found six of dimension 34, up to main class equivalence, which are counterexamples; Bright, Keita and Stevens (2025) confirmed the count by an independent computation. None of the six pairs extends to a triple. There are no others with n = 10, p = 2, k = 4: dimension 33 does not occur, lower values are excluded by Howard, and dimension 35 gives the difference 35 − 28 = 7 allowed by the conjecture.

In support of the conjecture, [M91a, Section 3] lists computed ranks. The nets in its Tables 1–3 (p ∥ n) come from difference matrices over finite groups, with orders 3, 5, 7, 12, 13, 15, 21, 24, 33 and 39; the only orders 4p with p odd that occur in the tables are 12 (p = 3) and 44 (p = 11, a net whose rank is the largest possible). The paper does not name the groups. We found no published p-rank computation for 5-nets from difference matrices over dihedral groups of order 4p, and no counterexample for an odd prime. Howard's thesis (2009, p. 115) remarks that the conjecture may still hold "over certain fields F_p, or for other orders of the net". Peeters's thesis (1995, Section 3.2), whose Chapter 3 is based on his paper on net graphs, states the conjecture and derives a consequence for (n − 1)-nets (Corollary 3.14); it gives no counterexample, and its computed ranks concern only Desarguesian nets of orders 4, 8, 9, 16, 25, 27 and 32. To our knowledge the counterexamples given here are the first for an odd prime. Peeters's article (1995) and Hachenberger–Jungnickel (1992, Section 6) state the conjecture and give no counterexample. Moorhouse's lecture notes (Section 15, file dated August 2026) state it for prime order only and mention no counterexample. The journal version of Howard–Myrvold was not accessible to us (listed below).

Existence of the underlying difference matrices is not new. Quinn (Ars Combin. 52 (1999) 289–295) proved that difference matrices with r rows and λ = 1 over a normal subgroup H and over G/H give one over G; with H = Z_p and G/H = Z_2² this yields four rows over the dihedral group of order 4p for p ≥ 5. See also Evans (2002, 2007) and Pan, Abel and Bunjamin (J. Combin. Des. 30 (2022) 298–314). What is new here, to our knowledge, is the p-rank of the nets and the failure of the inequality. (Only reviews and abstracts of these papers were read.)

Status: hand proofs below. The nets were also built and checked by computer, for the orders 20, 28, 44, 52 (§5) and 20, 28, 40, 44, 56, 80, 88 (§6). Derivations and programs were made by AI (Claude, Anthropic). Not peer reviewed, not formalised.

## 1. Construction

F = F_p. G = ⟨τ, c, s⟩ with τ^p = c² = s² = 1, c central, sτs = τ^{−1}: the dihedral group of order 4p. E = ⟨c, s⟩ ≅ Z_2². For e ∈ E let ε(e) = ±1 with e^{−1}τe = τ^{ε(e)}. Then ε(c) = 1, ε(s) = −1, and τ^b e = e τ^{ε(e)b}.

Let V = F_2² and X = V × F, so |X| = 4p. Let

| i | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| a_i | (0,0) | (1,0) | (0,1) | (1,1) |
| g_i | (0,0) | (1,1) | (1,0) | (0,1) |
| λ_i | 0 | 1 | 2 | 3 |

For j ∈ V put e_i(j) = c^{g_i·j} s^{a_i·j} and ε_i(j) = ε(e_i(j)) = (−1)^{a_i·j}. The functions ε_1, …, ε_4 are the four characters of V. They are linearly independent over F, because p is odd. Put k_2 = ε_4, k_1 = k_3 = k_4 = 0, and

β_i(j, ω) = λ_i ω + k_i(j), u_i(j, ω) = e_i(j) τ^{ε_i(j) β_i(j, ω)}.

The points of 𝒩 are the pairs (x, y) ∈ X × G. The line of (x, y) in class ∞ is x; its line in class i (i = 1, …, 4) has the label y u_i(x) ∈ G.

**Lemma 1.** 𝒩 is a 5-net of order 4p. The maps y ↦ hy (h ∈ G) are central translations with direction ∞.

*Proof.* Each class has n lines with n points each. A line of ∞ and a line of class i meet in one point. The lines g of class i and h of class l ≠ i meet in the points with u_l(x)^{−1}u_i(x) = h^{−1}g and y = h u_l(x)^{−1}. So we need x ↦ u_l(x)^{−1}u_i(x) to be a bijection X → G. Moving τ to the right,

u_l^{−1}u_i = τ^{−ε_lβ_l} e_l e_i τ^{ε_iβ_i} = e_l e_i τ^{ε_i(β_i − β_l)}.

Identify c^a s^b with (a, b) ∈ F_2². Then e_i(j) = μ_i j, where μ_i is the matrix with the rows g_i, a_i: μ_1 = 0, μ_3 = 1, μ_2 = [1 1; 1 0], μ_4 = μ_2² = [0 1; 1 1]. These are the elements of the field F_4, so μ_i + μ_l is invertible for i ≠ l, and e_l e_i determines j. For fixed j the exponent is ±((λ_i − λ_l)ω + k_i(j) − k_l(j)). It determines ω, because 0, 1, 2, 3 are distinct in F (this uses p ≥ 5). So the map is injective, hence bijective. The last statement is clear. ∎

## 2. Relation spaces over the dihedral group

A relation of a set of classes is a family of F-valued functions, one on the lines of each class, whose sum over the lines through each point is 0. N denotes the space of relations, so rank_p = kn − dim N. The constant relations have dimension k − 1. In this section K is a set of r rows u_i = e_i τ^{b_i} (e_i : X → E, b_i : X → F) of any difference matrix over G, i.e. x ↦ u_l^{−1}u_i is a bijection X → G for i ≠ l. Put ε_i = ε(e_i(x)).

E acts on N_K by left multiplication on the labels. Since p ∤ 4, N_K is the direct sum of its parts for the characters χ of E. A function with f(eg) = χ(e)f(g) has the form f(eτ^z) = χ(e)φ(z). We write φ as a polynomial of degree ≤ p − 1. For y = eτ^z we have y u_i(x) = e e_i τ^{ε_i z + b_i}, so the χ-part of N_K is

Λ_χ(K) = {(φ_i)_{i∈K} : Σ_i χ(e_i(x)) φ_i(ε_i z + b_i(x)) = 0 for all x, z}.

(A) *Leading coefficients.* If max deg φ_i = d and c_i is the coefficient of z^d in φ_i, then Σ_i (χε^d)(e_i(x)) c_i = 0 for all x.

(B) *Lowering the degree.* Left translation by D = τ − τ^{−1} maps Λ_χ into Λ_{χε}. In the coordinates φ_i it is, up to one common sign, Δφ(z) = φ(z + 1) − φ(z − 1). On polynomials of degree d with 1 ≤ d ≤ p − 1 it lowers the degree by exactly 1 and multiplies the leading coefficient by 2d ≠ 0. Its kernel is the constants, as p is odd. (D anticommutes with s and commutes with c.)

(C) *The class ∞.* dim N_{K∪∞} = Σ_{χ≠1} dim Λ_χ(K) + r + dim(Λ_ε(K) ∩ {all degrees ≤ p − 2}).

*Proof.* The component at ∞ is E-invariant, so only χ = 1 changes. There the condition is that S_x(z) = Σ_i φ_i(ε_i z + b_i) does not depend on z. Because p is odd, this means S_x(z + 1) = S_x(z − 1) for all z. The difference of the two sides is Σ_i ε_i (Δφ_i)(ε_i z + b_i), so the condition is (Δφ_i) ∈ Λ_ε(K). Finally Δ maps the polynomials of degree ≤ p − 1 onto those of degree ≤ p − 2, with kernel the constants. ∎

(D) *Independence for r ≤ 4.* For a non-trivial homomorphism ψ : G → {±1}, the r ≤ 4 rows (ψ(u_i(x)))_x are linearly independent over F.

*Proof.* The product of two different rows is balanced (2p values of each sign), because u_l^{−1}u_i is a bijection. Consider a dependency in which all occurring coefficients are non-zero, and multiply the columns by signs so that its first row is 1. One row: impossible. Two rows: the second row would be constant. Three rows 1, a, b: a, b and ab are balanced, so all four sign patterns of (a, b) occur, p times each; then c_1 + c_2a + c_3b = 0 on all patterns forces c = 0. Four rows 1, a, b, d: again all four patterns of (a, b) occur p times, and the dependency makes d a function of (a, b). This function is orthogonal (over ℤ) to 1, a and b, so d = ±ab. But 1, a, b, ab are independent over F, as p is odd. ∎

**Theorem 3.** Let K be a set of r rows, and suppose that for each of the three non-trivial ψ the rows ψ(u_i), i ∈ K, are independent over F (always true for r ≤ 4).

1. Λ_χ(K) = 0 for the two characters with χ(c) = −1. Non-zero elements of Λ_1(K) have even maximal degree d, those of Λ_ε(K) odd d, and in both cases Σ c_i = 0 for the leading coefficients.
2. Let U_d be the space of leading coefficient vectors of maximal degree d (in Λ_1 for d even, in Λ_ε for d odd), with 0. Then {Σ c_i = 0} = U_0 ⊇ U_1 ⊇ … ⊇ U_{p−1}, dim N_K = Σ_d dim U_d, and dim N_{K∪∞} = r + 2 Σ_{d odd} dim U_d.
3. dim N_{K∪∞} − dim N_K ≤ 1 + dim U_1 ≤ r. So omitting the class ∞ from K ∪ ∞ never violates the conjecture.
4. If r = 3, then dim N_{K∪∞} = 3 + 2 dim U_1 with dim U_1 ≤ 1, and the 4-net K ∪ ∞ satisfies the conjectured inequality for each of its four classes.

*Proof.* (1) By (A) and the assumption, the leading vector is 0 unless χε^d = 1. This never happens if χ(c) = −1. For χ = 1 it means d even, for χ = ε it means d odd. For χε^d = 1, (A) says Σ c_i = 0.
(2) dim Λ is the sum over d of the dimensions of the leading coefficient spaces. The constants in Λ_1 are those with sum 0. The inclusions follow from (B). For the last formula use (C); an element of Λ_ε has odd degree, hence degree ≤ p − 2.
(3) The difference is r + Σ_{d odd} dim U_d − Σ_{d even} dim U_d = r − Σ_{d<p−1 even}(dim U_d − dim U_{d+1}) − dim U_{p−1} ≤ r − (dim U_0 − dim U_1) = 1 + dim U_1 ≤ 1 + (r − 1).
(4) dim N_K ≤ 3 for a 3-net of order n with p ∥ n [M91a, Theorem 4.2], and dim U_0 = 2, so dim U_1 ≤ 1 and, if dim U_1 = 1, all U_d with d ≥ 2 vanish; if U_1 = 0 they vanish by (2). So dim N_{K∪∞} is 3 or 5, and the increment for ∞ is ≤ 1 + dim U_1 ≤ 2 by (3). Two rows and ∞ form the 3-net of the Cayley table of G. Its relation space has dimension 2 + dim Hom(G, F) = 2 by the same theorem, because G has no quotient of order p. So the increment for a row is ≤ 5 − 2 = 3. For k = 4 the conjecture asks for increments ≤ 3. ∎

## 3. Proof of Theorem 1

Now K = {1, 2, 3, 4} are the rows of §1. Here b_i = ε_iβ_i, so ε_i z + b_i = ε_i(z + β_i).

**Step 1: U_1(K) = {c ∈ F⁴ : Σ c_i = 0, Σ c_iλ_i = 0}, of dimension 2.** Elements of Λ_ε(K) of degree ≤ 1 are φ_i(z) = c_i z + c′_i with

0 = Σ_i ε_i (c_i ε_i(z + β_i) + c′_i) = z Σ c_i + ω Σ c_iλ_i + Σ_i (c_i k_i(j) + c′_i ε_i(j)) for all z, ω, j. (∗)

So the two sums vanish. Conversely, if they vanish, then there is exactly one c′ that satisfies (∗), because the ε_i are a basis of the functions on V. Explicitly, as k_2 = ε_4 is the only non-zero k_i: c′_4 = −c_2 and c′_1 = c′_2 = c′_3 = 0.

**Step 2: U_d(K) = 0 for d ≥ 2.** By Theorem 3(2) it is enough to show U_2 = 0. Let (φ_i) ∈ Λ_1(K) with φ_i(z) = c_i z² + d_i z + h_i. Then

Σ_i [c_i (z + β_i)² + d_i ε_i (z + β_i) + h_i] = 0 for all z, ω, j, with β_i = λ_iω + k_i(j).

This is a polynomial of degree ≤ 2 < p in z and in ω, so for each j every coefficient is 0. The coefficients of z², zω, ω² give Σ c_i = Σ c_iλ_i = Σ c_iλ_i² = 0, so c is a multiple of (1, −3, 3, −1). The coefficient of z gives 2c_2ε_4 + Σ_i d_iε_i = 0, so d_4 = −2c_2 and d_1 = d_2 = d_3 = 0. The coefficient of ω then gives 2c_2λ_2ε_4 + d_4λ_4ε_4 = 2c_2(λ_2 − λ_4)ε_4 = 0. So c_2 = 0, and c = 0. ∎

By Theorem 3(2), dim N_K = 3 + 2 = 5 and dim N_{K∪∞} = 4 + 2·2 = 8. So **rank_p 𝒩 = 5n − 8**, and the 4-subnet K has rank 4n − 5.

**Step 3: the subnets with three rows T and ∞.** By Theorem 3(4), dim N_{T∪∞} = 3 + 2 dim U_1(T). An element of Λ_ε(T) of degree 1 satisfies (∗) with c, c′ supported on T. The leading vector c ≠ 0 satisfies Σ c_i = Σ c_iλ_i = 0; since the λ_i are distinct, all three c_i (i ∈ T) are non-zero.

- T = {1, 2, 3}: c_2 ≠ 0, and (∗) requires c_2ε_4 + c′_1ε_1 + c′_2ε_2 + c′_3ε_3 = 0. This is impossible. So U_1(T) = 0 and **rank_p(T ∪ ∞) = 4n − 3**.
- T ∋ 4: the solution of Step 1 has c′_4 = −c_2 and c′_i = 0 for i ≠ 4, so it is supported on T. Hence dim U_1(T) = 1 and the rank is 4n − 5. ∎

An explicit basis of N_𝒩: four constant relations; and for each c in a basis of {Σ c_i = Σ c_iλ_i = 0} two relations,

- f_i(eτ^z) = ε(e)(c_i z + c′_i), f_∞ = 0;
- f_i(eτ^z) = c_i z² + 2c′_i z, f_∞(x) = −Σ_i (c_i b_i(x)² + 2c′_i b_i(x)).

Why the step fails: the special relation of the 3-subnet {1, 2, 3} needs the character ε_4, which only row 4 supplies. Without row 4 there is no element of U_1. With row 4 there is a two-dimensional space, and each of its elements counts twice as soon as ∞ is present.

Remark. The proof uses only that the λ_i are distinct, so any four distinct elements of F can be used.

## 4. Proof of Theorem 2

Map the point (x, y), x = (j, ω), y = eτ^z, to (j, e) ∈ V × E = F_2² × F_2². The fibres have p² points. The label y u_i(x) = e e_i(j)τ^{(…)} has the E-part e + μ_i j. So the n lines of each class are mapped, p to one, onto the 4 lines of a parallel class of AG(2, 4): j = const for ∞, and e + μ_i j = const for i = 1, …, 4, where μ_i runs through F_4. These are all five parallel classes of AG(2, 4).

Let T be a transversal, |T| = 4p, and let t(Q) be the number of its points over a point Q of AG(2, 4). Over each line of AG(2, 4) there are p lines of one class of 𝒩, and each contains one point of T. So Σ_{Q∈ℓ} t(Q) = p for each of the 20 lines ℓ. Adding this over the five lines through Q gives 5p = |T| + 4t(Q) = 4p + 4t(Q), so t(Q) = p/4. This is not an integer, as p is odd. So there is no transversal.

A line of a sixth parallel class would be a transversal, so 𝒩 does not extend to a 6-net. ∎

In particular the difference matrix has no fifth row. The argument does not depend on the k_i and λ_i: it applies to every 5-net of this shape. So for these nets of order 4p Theorem 1 cannot say anything about the revised conjecture. Violating 5-nets of other orders can extend: see Corollary 6 in §6 for a 6-net of order 40 and a 9-net of order 88 that contain such 5-nets.

## 5. Computer check

`code/check_net.py` was written from the formulas of §1 only. It realises G as pairs (bit, affine map z ↦ ±z + t). It checks the difference matrix, the net axioms (n points on each line, every two lines of different classes meet in exactly one point), all ranks of the 3-, 4- and 5-class subnets, and the covering identity of §4 (the lines over the five lines through Q cover the fibre of Q five times and every other point once).

| p | n | rank_p 𝒩 | omit row 4 | omit ∞, 1, 2 or 3 | conjectured difference | difference, omitting row 4 | difference, other classes |
|---|---|---|---|---|---|---|---|
| 5 | 20 | 92 | 77 | 75 | ≥ 16 | **15** | 17 |
| 7 | 28 | 132 | 109 | 107 | ≥ 24 | **23** | 25 |
| 11 | 44 | 212 | 173 | 171 | ≥ 40 | **39** | 41 |
| 13 | 52 | 252 | 205 | 203 | ≥ 48 | **47** | 49 |

The transposed matrix gives the same ranks. Adding the all-one word changes nothing, since it is the sum of the lines of a class; so working modulo that word lowers all ranks by 1 and leaves the differences unchanged. For p = 5, 7 a second elimination routine (pure Python, sparse) gives the same ranks. The 3-subnets have dim N = 3 exactly for the row triples {1, 2, 4}, {1, 3, 4}, {2, 3, 4}, and dim N = 2 otherwise. Controls: the Howard–Myrvold net (34, and 28 four times, over F_2) and five classes of AG(2, 7) (25, and 22 five times: equality in the conjecture).

`python code/check_net.py 5 7 11 13` takes about ten seconds. For the first control, give a saved copy of [HM-page] as the first argument.

## 6. The orders 2^m p, and all ranks for four rows

The construction of §1 is the case m = 2 of a family of nets of order 2^m p. For four rows of this family the relation spaces of all subnets can be determined. The proofs are by hand and use only §2 and this section.

### 6.1 The family

Let m ≥ 2, q = 2^m, p an odd prime, F = F_p, n = qp; then p ∥ n. Let V = E = F_q, written additively as elementary abelian 2-groups, and let ε : E → {±1} be a non-trivial character. Let

G = Z_p ⋊ E = {e τ^z : e ∈ E, z ∈ F}, e^{−1} τ e = τ^{ε(e)}.

So G ≅ Z_2^{m−1} × D with D dihedral of order 2p; for m = 2 this is the group of §1. Choose pairwise distinct μ_1, …, μ_r ∈ F_q, pairwise distinct λ_1, …, λ_r ∈ F (so r ≤ min(q, p)) and arbitrary functions k_1, …, k_r : V → F. For x = (j, ω) ∈ X = V × F put

ε_i(j) = ε(μ_i j), β_i(j, ω) = λ_i ω + k_i(j), u_i(j, ω) = (μ_i j) τ^{ε_i(j) β_i(j, ω)}.

As in §1, the points are (x, y) ∈ X × G, the line of (x, y) in class ∞ is x, and its line in class i has the label y u_i(x). (§1 is q = 4 with the four matrices μ_i given there and λ = (0, 1, 2, 3).)

**Lemma 2.** This is an (r + 1)-net of order n, and y ↦ hy (h ∈ G) are central translations with direction ∞. The functions ε_1, …, ε_r are linearly independent over F.

*Proof.* From τ^b g = g τ^{ε(g)b} for g ∈ E we get u_l^{−1}u_i = ((μ_i − μ_l)j) τ^{ε_i(β_i − β_l)}. For i ≠ l the E-part determines j, and then the exponent ±((λ_i − λ_l)ω + k_i(j) − k_l(j)) determines ω. So x ↦ u_l^{−1}u_i is a bijection X → G, and the proof of Lemma 1 applies. If ψ is a non-trivial character of E, then μ ↦ ψ(μ ·) is an injective homomorphism from F_q to the characters of V. So for each such ψ the functions ψ(μ_i j) are r distinct characters of V, and these are independent over F because p ∤ |V|. ∎

**§2 for G.** The statements (A), (B), (C) of §2 and Theorem 3(1), (2) hold for G, with the same proofs, for rows for which ψ(u_1), …, ψ(u_r) are independent over F for every non-trivial character ψ of E; "the two characters with χ(c) = −1" becomes "all characters χ ∉ {1, ε}". (The characters of E have values ±1 ∈ F, p ∤ |E|, and D = τ − τ^{−1} commutes with e ∈ E if ε(e) = 1 and anticommutes with e if ε(e) = −1.) By Lemma 2 the hypothesis is satisfied for every set of rows of the family. So with the spaces U_d(K) of leading coefficient vectors, for every set K of r rows,

{Σ c_i = 0} = U_0(K) ⊇ U_1(K) ⊇ …, dim N_K = Σ_d dim U_d(K), dim N_{K∪∞} = r + 2 Σ_{d odd} dim U_d(K).   (6.1)

### 6.2 The dimensions

For a set K of rows let S_K ⊂ F^V be the span of the ε_i, i ∈ K; its dimension is |K|.

**Lemma 3.** Let K be a set of r rows of the family.

1. Every c ∈ U_d(K) satisfies Σ_i c_i λ_i^a = 0 for a = 0, …, d. So U_d(K) = 0 for d ≥ r − 1.
2. U_1(K) = {c ∈ F^K : Σ c_i = 0, Σ c_i λ_i = 0, Σ c_i k_i ∈ S_K}.

*Proof.* Since b_i = ε_i β_i, we have ε_i z + b_i = ε_i(z + β_i). An element (φ_i) of maximal degree d ≤ p − 1 with c ≠ 0 lies in Λ_χ(K) with χ = ε^d (Theorem 3(1)), so Σ_i ε_i^d φ_i(ε_i(z + λ_i ω + k_i(j))) = 0 for all z, ω ∈ F and j ∈ V. For fixed j this is a polynomial of degree ≤ p − 1 in z and in ω, so all its coefficients are 0. Its part of total degree d is Σ_i c_i (z + λ_i ω)^d. As the binomial coefficients C(d, a), d ≤ p − 1, are not 0 in F, this gives (1); for d ≥ r − 1 the Vandermonde determinant of the λ_i gives c = 0.
For (2), an element φ_i(z) = c_i z + c′_i lies in Λ_ε(K) iff z Σ c_i + ω Σ c_i λ_i + Σ_i (c_i k_i(j) + c′_i ε_i(j)) = 0 for all z, ω, j. ∎

Now let K = {1, 2, 3, 4} (so p ≥ 5) and T_i = K ∖ {i}. Let c^{(i)} be the vector supported on T_i with Σ_l c^{(i)}_l = Σ_l c^{(i)}_l λ_l = 0. It is unique up to a factor, and its three coordinates on T_i are not 0. Put

- s_i = 1 if Σ_l c^{(i)}_l k_l ∈ S_{T_i}, and s_i = 0 otherwise;
- u_1 = dim U_1(K) ∈ {0, 1, 2} and u_2 = dim U_2(K) ∈ {0, 1}.

**Theorem 4.** For four rows of the family:

1. The dimensions of the relation spaces are

| classes | {i, l} | {i, l, ∞} | T_i | T_i ∪ ∞ | K | K ∪ ∞ |
|---|---|---|---|---|---|---|
| dim N | 1 | 2 | 2 + s_i | 3 + 2s_i | 3 + u_1 + u_2 | 4 + 2u_1 |

2. If u_2 = 1, then s_1 = s_2 = s_3 = s_4 = 1.
3. The conjectured inequality holds for every subnet of the 5-net K ∪ ∞ and every class of it, except in this case: the subnet is K ∪ ∞ itself, the omitted class is a row i, u_1 = 2 and s_i = 0. Then rank_p(K ∪ ∞) − rank_p(T_i ∪ ∞) = n − 5, one less than the conjectured n − 4.
4. If all k_i lie in S_K (for q = 4 this is always so), then u_1 = 2, and s_i = 0 if and only if t_i ≠ 0, where t_i is the coefficient of ε_i in Σ_l c^{(i)}_l k_l ∈ S_K. For suitable k_i ∈ S_K the vector (t_1, …, t_4) is any given vector of F⁴. So the set of rows whose omission violates the conjecture can be any subset of the four rows.

*Proof.* (1) For two rows U_d = 0 for d ≥ 1 by Lemma 3(1). For T_i, U_2 = 0 by Lemma 3(1), and by Lemma 3(2) U_1(T_i) is spanned by c^{(i)} if s_i = 1 and is 0 otherwise. For K, U_3 = 0 and Lemma 3(1) bounds dim U_1 by 2 and dim U_2 by 1. Now use (6.1).
(2) Let φ_i(z) = c_i z² + c′_i z + c″_i be an element of Λ_1(K) with c ≠ 0. Then Σ c_i λ_i^a = 0 for a = 0, 1, 2, so no c_i is 0. In Σ_i [c_i(z + β_i)² + c′_i ε_i (z + β_i) + c″_i] = 0 the coefficient of z (with ω⁰) and the coefficient of ω (with z⁰) are

2 Σ_i c_i k_i + Σ_i c′_i ε_i = 0 and 2 Σ_i c_i λ_i k_i + Σ_i c′_i λ_i ε_i = 0 on V.   (6.2)

Fix a row l and subtract λ_l times the first equation from the second. With d_i = c_i(λ_i − λ_l) this says 2 Σ_{i≠l} d_i k_i ∈ S_{T_l}. The vector d is not 0, is supported on T_l, and satisfies Σ d_i = Σ d_i λ_i = 0. So it is a multiple of c^{(l)}, and s_l = 1.
(3) The conjecture asks for increments of dim N of at most k − 1 when a class is omitted from a k-subnet.
{i, l} and {i, l, ∞}: the increments are 1 and 1. T_i: 1 + s_i ≤ 2. T_i ∪ ∞: 1 + 2s_i ≤ 3 for a row, 1 + s_i ≤ 3 for ∞. K: 1 + u_1 + u_2 − s_i ≤ 3, since u_1 ≤ 2 and u_2 = 1 implies s_i = 1. K ∪ ∞ without ∞: 1 + u_1 − u_2 ≤ 3. K ∪ ∞ without the row i: 1 + 2(u_1 − s_i), which is ≤ 3 unless u_1 = 2 and s_i = 0, and then it is 5; the bound is 4.
(4) The ε_i are independent; for q = 4 they are all four characters of V, so S_K = F^V. If all k_i ∈ S_K, the last condition in Lemma 3(2) is empty, so u_1 = 2; and an element of S_K lies in S_{T_i} iff its coefficient at ε_i is 0. For the last claim take k_1 = α_2 ε_2, k_2 = α_1 ε_1 + α_3 ε_3 + α_4 ε_4, k_3 = k_4 = 0. Then t_2 = c^{(2)}_1 α_2 and t_i = c^{(i)}_2 α_i for i ≠ 2, with factors that are not 0. ∎

The number u_2 is also explicit. Let d ≠ 0 satisfy Σ d_i λ_i^a = 0 for a = 0, 1, 2. By (6.2) and the constant term, u_2 = 1 if and only if there are a_i ∈ F with Σ d_i k_i = Σ a_i ε_i and Σ d_i λ_i k_i = Σ a_i λ_i ε_i on V, and Σ_i (d_i k_i² − 2a_i ε_i k_i) is constant on V. For instance u_2 = 1 for k_i = g + λ_i h with any g, h : V → F.

### 6.3 Violating nets that extend

Now take one special choice with any number of rows: 4 ≤ r ≤ min(q, p), any distinct μ_1, …, μ_r and λ_1, …, λ_r,

k_2 = ε_4, and k_i = 0 for all i ≠ 2.

Let ℳ_r be the resulting (r + 1)-net with the classes ∞, 1, …, r. For q = 4 = r and λ = (0, 1, 2, 3) it is the net 𝒩 of §1. Write C(s, 2) = s(s − 1)/2 and f(s) = ⌊s²/4⌋.

**Theorem 5.** Let A be a set of a ≥ 3 rows of ℳ_r.

| A | dim N_A | dim N_{A∪∞} |
|---|---|---|
| 2 ∉ A | C(a, 2) | a + 2f(a − 1) |
| 2 ∈ A, 4 ∉ A | a − 1 + C(a − 2, 2) | a + 2f(a − 2) |
| 2, 4 ∈ A | 2a − 3 + C(a − 3, 2) | a + 2f(a − 2) + 2 |

Among all pairs (subnet of ℳ_r, omitted class), the conjectured inequality fails exactly for the subnets A ∪ ∞ with 2, 4 ∈ A and a ≥ 4 even, when the row 4 is omitted. There, with k = a + 1, the difference of the ranks is n − k, one less than the conjectured n − k + 1.

*Proof.* We determine U_d = U_d(A) and use (6.1). Note that dim U_0 = a − 1, and that for a set B of b rows the space {c ∈ F^B : Σ c_i λ_i^e = 0 for e = 0, …, d} has dimension max(b − 1 − d, 0) (Vandermonde). If c is such a vector for B = A ∖ {2}, then (c_i z^d)_i is a relation in Λ_{ε^d}(A) for every d ≤ p − 1, since k_i = 0 for i ≠ 2 and Σ_i c_i (z + λ_i ω)^d = 0; so c ∈ U_d(A). The same holds with B = A if 2 ∉ A.

*2 ∉ A.* By Lemma 3(1) and the last remark, dim U_d = max(a − 1 − d, 0).

*2 ∈ A, 4 ∉ A.* For c ∈ U_1, Lemma 3(2) gives c_2 ε_4 ∈ S_A, so c_2 = 0. As U_d ⊂ U_1 for d ≥ 1, dim U_d = max(a − 2 − d, 0) for d ≥ 1.

*2, 4 ∈ A.* The condition on the k_i in Lemma 3(2) is satisfied, so dim U_1 = a − 2. For an element of Λ_1(A) of maximal degree 2 the equations (6.2) hold with the sums over A. The first gives c′_4 = −2c_2 and c′_i = 0 for i ≠ 4; the second then gives 2c_2(λ_2 − λ_4)ε_4 = 0, so c_2 = 0. As U_d ⊂ U_2 for d ≥ 2, dim U_d = max(a − 2 − d, 0) for d ≥ 2.

Since (s − 1) + (s − 3) + … = f(s) (positive terms), these values and (6.1) give the table. All degrees that occur are ≤ a − 1 ≤ p − 1. In the same way, or directly, one or two rows give dim N_A = a − 1 and dim N_{A∪∞} = a.

*Increments.* Use f(s) − f(s − 1) = ⌊s/2⌋. The bound for A ∪ ∞ is a. Omitting ∞ is Theorem 3(3), or the table. Omitting a row from A ∪ ∞:
if 2 ∉ A: 1 + 2⌊(a − 1)/2⌋ ≤ a;
if 2 ∈ A, 4 ∉ A: 1 for the row 2, and 1 + 2⌊(a − 2)/2⌋ ≤ a − 1 for another row;
if 2, 4 ∈ A: 3 for the row 2; for a row i ≠ 2, 4 it is 1 + 2⌊(a − 2)/2⌋ ≤ a − 1 if a ≥ 4, and 5 − 2 = 3 if a = 3; for the row 4 it is 3 + 2⌊(a − 2)/2⌋, which is a for odd a and **a + 1 for even a**.
Omitting a row from A (the bound is a − 1): a − 1 if 2 ∉ A; if 2 ∈ A, 4 ∉ A, 1 for the row 2 and a − 2 for another row; if 2, 4 ∈ A, a − 1 for the row 4, 2 for the row 2, and for another row a − 2 if a ≥ 4 and 3 − 1 = 2 if a = 3. For a ≤ 2 all increments are 1, and 0 for a single class. ∎

**Corollary 6.** Let p be an odd prime, m ≥ 2, q = 2^m, n = qp, and let k be odd with 5 ≤ k ≤ min(q, p) + 1.

1. There is a k-net of order n with a (k − 1)-subnet such that the difference of the p-ranks is n − k. So for every odd k ≥ 5 the conjecture for arbitrary nets fails for k-nets, at infinitely many orders and for every prime p ≥ k − 1. For k = 5 it fails for every order 2^m p with m ≥ 2, p ≥ 5; the p-ranks are 5n − 8 and 4n − 3.
2. If k ≤ min(q, p), this k-net lies in a net of order n with min(q, p) + 1 classes. In particular, for m ≥ 3 and p ≥ 5 there are violating 5-nets that extend to a 6-net, for instance at order 40; and for q = 2^m ≥ 8 and p ≥ q there is a (q + 1)-net of order qp that contains a violating 5-net, for instance a 9-net of order 88.
3. If q ≤ p, every net of the family with r = q rows and the class ∞ has no transversal. In particular ℳ_q is a maximal net.

*Proof.* (1) and (2): Theorem 5 for a = k − 1 and r = min(q, p). For k = 5 the dimensions are 4 + 2f(2) + 2 = 8 and 3 + 2f(1) = 3. (3) As in §4, (j, ω, eτ^z) ↦ (j, e) maps the lines of the net onto the lines of AG(2, q), and all q + 1 parallel classes occur. Let t(Q) be the number of points of a transversal over the point Q. The sum of t over every line of AG(2, q) is p. Adding over the q + 1 lines through Q gives (q + 1)p = qp + q t(Q), so t(Q) = p/q, which is not an integer. ∎

**What this means for extendability.** The counterexamples of order 4p in §1 are maximal nets (Theorem 2), but this is not a general feature of violating nets. A violating 5-net can have n pairwise disjoint transversals, and it can lie in a net with many more classes. So a hypothesis such as "the net has a transversal" or "the net extends to a net with K classes", for a fixed K, does not save the original conjecture. The revised conjecture (nets completable to an affine plane, p ∥ n) is not affected: we do not know whether any net of this section lies in an affine plane. The nets here have at most min(q, p) + 1 ≤ √n + 1 classes.

**Where the second lost dimension comes from.** Let K be any set of rows for which the rows ε(u_i) are independent. For c ∈ U_1(K) write Σ_l c_l β_l = Σ_l a_l(c) ε_l with β_l = ε_l b_l; the a_l(c) are unique. Then U_1(K ∖ i) = {c ∈ U_1(K) : c_i = 0, a_i(c) = 0}. So omitting a row can lower dim U_1 by 2, and by (6.1) dim U_1 counts twice when ∞ is present. For an abelian group the ε_l are replaced by the constants, which do not depend on K; the condition a_i(c) = 0 disappears, and only one dimension can be lost.

**Groups of order 4p, and p = 3.** For p ≥ 5 the dihedral group is the only non-abelian group of order 4p with a difference matrix of three or more rows: the Sylow p-subgroup is normal, a cyclic Sylow 2-subgroup excludes a third row, and Z_2² can act on Z_p non-trivially in only one way up to automorphism. (For p ≥ 5 §1 gives four rows.) For p = 3 the group A_4 also has difference matrices with three rows. For p = 3 the family has no four rows. The dihedral group of order 12 does have difference matrices with four rows (3456 normalised ones, up to the order of the last two rows; none with five), but in all of them the 5-net and its five 4-subnets have only the constant relations; every net of a difference matrix over a group of order 12 satisfies the conjecture for p = 3 (Theorem CT4 of the [note on central translations](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture/blob/main/notes/nets-with-central-translations-order-4p.md)).

**Not determined.** For five or more rows and general k_i we have no list of dimensions. Within this family (action of order 2) the bound is not missed by more than 1 for four rows and for the nets ℳ_r. For actions of order d ≥ 3 both things happen: see §8 (an 8-net of order 63 that misses the bound by 2).

### 6.4 Computer check

The two programs were written from the formulas above, without reading the programs of the first derivation. They realise G by pairs (e, z ↦ ±z + t) and check the net axioms on the incidence matrix (every line has n points, two lines of different classes meet in exactly one point).

`code/check_family.py m p` (Theorem 4) computes the p-rank of all 31 sets of classes of nets with four rows by elimination and compares them with the table, where u_1, u_2 and s_i are computed from their definitions in 6.2. The nets are ℳ_4, k = 0, random k_i : V → F, random k_i ∈ S_K, k_i = g + λ_i h, mixed cases, and prescribed sets of violating rows, with random μ_i and λ_i. For the orders 20, 28, 44, 40, 56 (18 nets each) and 80 (3 nets) all values agree. All of u_1 = 0, 1, 2 and u_2 = 0, 1 occur.

`code/check_extensions.py m p r` (Theorem 5) computes dim N for **every** set of classes of ℳ_r and tests every pair (subnet, omitted class). All dimensions agree with Theorem 5, and the violations are exactly the predicted ones:

| n | net | k | pairs (k-subnet, class) | violations | rank_p of the k-subnet | rank_p without row 4 | difference | conjectured |
|---|---|---|---|---|---|---|---|---|
| 20 = 4·5 | ℳ_4, 5 classes | 5 | 5 | 1 | 92 | 77 | **15** | ≥ 16 |
| 40 = 8·5 | ℳ_5, 6 classes | 5 | 30 | 3 | 192 | 157 | **35** | ≥ 36 |
| | | 6 | 6 | 0 | | | | |
| 80 = 16·5 | ℳ_5, 6 classes | 5 | 30 | 3 | 392 | 317 | **75** | ≥ 76 |
| | | 6 | 6 | 0 | | | | |
| 56 = 8·7 | ℳ_7, 8 classes | 5 | 280 | 10 | 272 | 221 | **51** | ≥ 52 |
| | | 6 | 168 | 0 | | | | |
| | | 7 | 56 | 5 | 376 | 327 | **49** | ≥ 50 |
| | | 8 | 8 | 0 | | | | |
| 88 = 8·11 | ℳ_8, 9 classes | 5 | 630 | 15 | 432 | 349 | **83** | ≥ 84 |
| | | 6 | 504 | 0 | | | | |
| | | 7 | 252 | 15 | 600 | 519 | **81** | ≥ 82 |
| | | 8 | 72 | 0 | | | | |
| | | 9 | 9 | 1 | 764 | 685 | **79** | ≥ 80 |

For k = 3 and k = 4 there are no violations. At order 40 the three violating 5-subnets are {∞, 1, 2, 3, 4}, {∞, 1, 2, 4, 5} and {∞, 2, 3, 4, 5}, each time with row 4 omitted; the 6-net has rank 229 = 6n − 11.

Each run takes less than a minute; the outputs are `code/check_family.out` and `code/check_extensions.out`. The statement on the four-row matrices of the dihedral group of order 12 is from a separate complete enumeration (6336 normalised orthomorphisms, 3456 orthogonal pairs, no triple).

## 7. Known nets: all stages

§6 shows that the conjectured step can fail at several values of k. Here we test every step in large nets that were already known. For a net with classes 1, …, k and p ∥ n, and for every set K of classes and every i ∈ K, we compare

rank_p(K) − rank_p(K ∖ i) with the conjectured bound n − |K| + 1.

Equivalently, dim N_K − dim N_{K∖i} ≤ |K| − 1. The *excess* of the pair (K, i) is the left side minus the right side; the pair violates the conjecture if the excess is positive. This section contains computations only.

**Data.** The nets come from the design database of SageMath (`sage/combinat/designs/database.py`), which takes most of its matrices from the *Handbook of Combinatorial Designs*. Every difference matrix, Latin square, orthogonality relation and net axiom was checked before the ranks were computed.

### 7.1 A 6-net of order 14 with p = 2

Todorov (2012) gave the first four mutually orthogonal Latin squares of order 14. With rows, columns and the four squares as classes they form a 6-net of order 14 = 2·7, so p = 2 and p = 7 both satisfy the assumption p² ∤ n of the original conjecture.

| number of classes | subsets | 2-rank (all subsets) | 7-rank (all subsets) |
|---|---|---|---|
| 1 | 6 | 14 = n | 14 = n |
| 2 | 15 | 27 = 2n − 1 | 27 = 2n − 1 |
| 3 | 20 | 40 = 3n − 2 | 40 = 3n − 2 |
| 4 | 15 | 53 = 4n − 3 | 53 = 4n − 3 |
| 5 | 6 | **63 = 5n − 7** | 66 = 5n − 4 |
| 6 | 1 | **67 = 6n − 17** | 78 = 6n − 6 |

- For p = 2 the last step is 67 − 63 = **4**, for each of the six 5-subnets. The conjecture asks for at least n − 5 = 9. These six pairs are the only violations; the steps up to k = 5 satisfy the conjecture, with equality at k = 5 (63 − 53 = 10 = n − 4).
- The bound obtained by adding up all steps, rank_p ≥ kn − k(k − 1)/2, also fails: 67 < 69. It holds for the Howard–Myrvold net and for the nets of §1.
- For p = 7 there is no violation.
- The four squares have exactly 12 common transversals. A seventh class would need 14 disjoint ones. So the 6-net is maximal, it does not lie in an affine plane, and it says nothing about the revised conjecture.

*Structure.* Modulo the five trivial relations (two whole classes) the relations over F_2 have dimension 12. Each 5-subnet carries a 3-dimensional part of this space, and no 4-subnet carries any non-trivial relation. In every relation each class contributes an even number of lines. The class-preserving automorphism group has order 7 and acts without fixed points on the points; with permutations of the classes the group has order 126.

*Which squares.* SageMath attributes its squares to I. Wanless and the existence result to Todorov. Janiszczak and Staszewski print a permutation array for n = 14 and state that it corresponds to Todorov's difference matrix. We rebuilt the 6-net from that array. It has the same ranks, and it is isomorphic to the net of the squares in SageMath.

*The rank is not forced by the usual duality argument.* For even n and k the code C of the net and the code D generated by the differences of parallel lines satisfy D ⊆ C^⊥ and dim D = dim C − k, hence dim C ≤ (n² + k)/2. For n = 10, k = 6 this gives 53, less than the 55 allowed by the trivial relations. For n = 14, k = 6 it gives 101, more than the trivial bound 79. So the 12 extra relations are a property of this net.

*Is this known?* We do not know, and we make no claim of priority. Moorhouse's tables [M91a, Table 4] contain nets of order 14 with 4 and 5 classes (from squares of Zhu and of Todorov, 1985), all with the largest possible 2-rank and 7-rank. For the four squares of 2012 we found no rank in the literature that we could read. The abstract of Todorov's paper does not mention ranks or codes; we have not read the paper itself. Howard's thesis (2009) treats nets of order 4m + 2 with p = 2, which is exactly this setting, although it is three years older than the four squares; it proves rank_2 ≥ 51 for any 6-net of order 14 (Corollary 5.9) and lists 70 as the bound that the conjecture would give (Table 1), and a full-text search finds no example of such a net in it.

### 7.2 Difference matrices over abelian groups

The classes are the columns of the matrix and the class ∞, as in §1. All groups in this table are abelian.

| matrix (n, r; 1) | classes | p | dim N | violating pairs | checked by |
|---|---|---|---|---|---|
| (12, 6; 1) | 7 | 3 | 11 | 0 | two programs |
| (21, 6; 1) | 7 | 3, 7 | 11, 11 | 0 | two programs |
| (24, 8; 1) | 9 | 3 | 15 | 0 | two programs |
| (28, 6; 1) | 7 | 7 | 11 | 0 | two programs |
| (33, 6; 1) | 7 | 3, 11 | 11, 11 | 0 | two programs |
| (35, 6; 1) | 7 | 5, 7 | 11, 17 | 0 | two programs |
| (39, 6; 1) | 7 | 3, 13 | 11, 11 | 0 | two programs |
| (45, 7; 1) | 8 | 5 | 14 | 0 | two programs |
| (44, 6; 1) | 7 | 11 | 11 | 0 | one program |
| (48, 9; 1) | 10 | 3 | 17 | 0 | one program |
| (51, 6; 1) | 7 | 3, 17 | 11, 11 | 0 | one program |
| (52, 6; 1) | 7 | 13 | 11 | 0 | one program |
| (55, 7; 1) | 8 | 5, 11 | 16, 16 | 0 | one program |
| (56, 8; 1) | 9 | 7 | 25 | 0 | one program |
| (60, 6; 1) | 7 | 3, 5 | 11, 11 | 0 | one program |
| (75, 8; 1) | 9 | 3 | 15 | 0 | one program |

In every case the largest excess is exactly 0: the conjectured bound is attained and never missed.

### 7.3 Nets that are not given by a difference matrix

The nets of quasi-difference matrices (QDM) have order m + u for an (m, k; 1, 1; u)-matrix; the hole of order u is filled with a Desarguesian net.

| source | n | classes | p | dim N | violating pairs | checked by |
|---|---|---|---|---|---|---|
| 2 MOLS | 10 | 4 | 2, 5 | 3, 3 | 0 | two programs |
| 5 MOLS | 12 | 7 | 3 | 11 | 0 | two programs |
| 4 MOLS (§7.1) | 14 | 6 | 2 | **17** | **6** | two programs |
| 4 MOLS (§7.1) | 14 | 6 | 7 | 6 | 0 | two programs |
| 4 MOLS | 15 | 6 | 3, 5 | 9, 11 | 0 | two programs |
| 3 MOLS | 18 | 5 | 2 | 4 | 0 | two programs |
| QDM (19, 6; 1, 1; 1) | 20 | 6 | 5 | 5 | 0 | two programs |
| QDM (21, 5; 1, 1; 1) | 22 | 5 | 2, 11 | 4, 4 | 0 | two programs |
| QDM (21, 6; 1, 1; 5) | 26 | 6 | 2, 13 | 5, 5 | 0 | two programs |
| QDM (25, 6; 1, 1; 5) | 30 | 6 | 2, 3, 5 | 5, 5, 5 | 0 | two programs |
| QDM (33, 6; 1, 1; 1) | 34 | 6 | 2, 17 | 5, 5 | 0 | one program |
| QDM (37, 6; 1, 1; 1) | 38 | 6 | 2, 19 | 5, 5 | 0 | one program |
| QDM (35, 7; 1, 1; 7) | 42 | 7 | 2, 3, 7 | 7, 7, 6 | 0 | one program |
| QDM (54, 7; 1, 1; 8) | 62 | 7 | 2, 31 | 6, 6 | 0 | one program |

The pair of squares of order 10 in this table is the one stored in SageMath, not the Howard–Myrvold pair.

**Summary.** In these nets no step fails for an odd prime p. The only violations are the six pairs of the 6-net of order 14 with p = 2. For odd p the only violating nets we know are those of §1 and §6, which come from non-abelian groups; the difference matrices of 7.2 are all over abelian groups, so this table does not test other non-abelian groups.

### 7.4 Programs

`code/check_known_nets.py` computes the rank of every set of classes directly from its own incidence matrix; it reads the SageMath file as text (the path is given in the environment variable `SAGE_DATABASE`; the file is not part of this repository). The first program works with one null space and its restrictions. The two programs were written independently and agree in all rows marked "two programs". As a control, the net 𝒩 of §1 with p = 5 gives dim N = 8 and exactly one violating pair. `code/order14_structure.py` finds the automorphisms and the weights of the relations of the 6-net of order 14, and `code/order14_todorov.py` does the comparison with the array of Janiszczak and Staszewski. Each of the last two takes seconds, the first about a minute.

### Additional references for §7

- D. T. Todorov, *Four mutually orthogonal Latin squares of order 14*, J. Combin. Des. 20 (2012) 363–367, [doi:10.1002/jcd.21298](https://doi.org/10.1002/jcd.21298). Abstract only.
- I. Janiszczak, R. Staszewski, *Isometry invariant permutation codes and mutually orthogonal Latin squares*, J. Combin. Des. (2019), [arXiv:1812.06886](https://arxiv.org/abs/1812.06886). The passage on n = 14 and its generators.
- The SageMath Developers, `sage/combinat/designs/database.py`, [documentation](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/designs/database.html).
- The duality argument for n = 10 is in A. Chmara's [honours project](https://carleton.ca/math/wp-content/uploads/Adam-Chmara-Honours-Project.pdf) (Carleton University), Propositions 4.2 and 4.3, which follows Howard's thesis.

## 8. Odd order, an even number of classes, and failures by more than 1

[`notes/centre-class-formula-and-excess.md`](notes/centre-class-formula-and-excess.md) treats difference matrices over G = Z_p ⋊ H (p ∤ |H|) where H acts on Z_p through a character of order d.

- For every group G and every set K of rows, d(K ∪ ∞) = d(K) + 1 + dim H¹(G, N_K), where N_K is the space of relations (Theorem 1).
- If the rows alone satisfy their stage, the bound is missed by at most d − 1 when the centre class is added, and a failure by e needs at least 2 + (e + 1)(e + 2)/2 rows (Theorem 3). For d = 1 (a normal p-complement) there is no failure.
- For every d ≥ 2 there are nets with 1 + d(d + 1)/2 rows that miss the bound by at least d − 1 (Theorem 4).
- **Order 63 = 9·7, p = 7, G = Z_7 ⋊ F_9 (d = 3):** an 8-net with rank_7 = 486 whose 7-subnet without row 0 has rank 432. The difference is 54 < 56 = n − k + 1. So for an odd prime the conjecture also fails for a net of odd order, for an even number of classes, and by 2. The group table and the 7 × 63 difference matrix are in [`code/centre-class/order63_net_tables.txt`](code/centre-class/order63_net_tables.txt). The ranks were computed by three programs written independently; all 1016 pairs (set of classes, class) were checked, and exactly 7 violate the bound.
- By the same theorem there is a 12-net of order 3328 = 256·13 that misses the bound by at least 3 and a 17-net of order 775 = 25·31 that misses it by at least 4. These two rest on the proof only; the incidence matrices are too large for our check.

**Five classes: a criterion.** [`notes/stage-five-criterion-and-small-cases.md`](notes/stage-five-criterion-and-small-cases.md) treats four rows and the centre class. Suppose the 4-net of the rows satisfies its own stage. Then the 5-net violates the bound at a row if and only if d = 2 and the Z_p-parts of the rows have the form β_l = f + λ_l g + Σ_m a_{lm} ε_m with four distinct λ_l and a certain coefficient t_i ≠ 0 (Theorem 5); the bound is then missed by exactly 1. So in this range the violations are exactly those of the shape of §1 and §6. Four distinct elements of F_p are needed, hence p ≥ 5: for p = 3 such a 5-net satisfies the bound (Theorem 6). Checked on 272 pairs (net, row) of order 20 and on all 3456 four-row difference matrices over D_12; programs in `code/stage-five/`.

For p = 2 a failure by more than 1 (§7.1) and a failure with an even number of classes (Howard–Myrvold, k = 4) were known or shown above; the statements here concern odd primes. We do not know whether any of these nets lies in an affine plane.

**Without a group: the prime 2, and order 21.** [`notes/group-free-form-prime-two-and-order-21.md`](notes/group-free-form-prime-two-and-order-21.md) compares the two kinds of failure. The quantity that H¹ computes above is dim(C_i ∩ C_T) − 1, where C_i and C_T are the spans of the lines of the class i and of the other classes; it is defined for every net. For n ≡ 2 (mod 4) no difference matrix over a group of order n has three rows (known: Hall–Paige 1955, Drake 1979), so a net that violates the bound for p = 2 ∥ n is never the net of a difference matrix with its centre class. The Howard–Myrvold net has no central translation other than the identity, in any of its four directions (computed). For odd order below 63 the candidates are the non-abelian groups of orders 21, 39, 55 and 57: the note gives a difference matrix with four rows over Z_7 ⋊ Z_3 (found by computer; its 5-net satisfies the bound at every stage for p = 3 and p = 7), and whether this group has five rows is not decided. Programs in `code/group-free/`.

## Literature

Read for this note (the statements of the conjecture and what is said about counterexamples):

- [M91a] G. E. Moorhouse, *Bruck nets, codes, and characters of loops*, Des. Codes Cryptogr. 1 (1991) 7–29, [author's version](https://ericmoorhouse.org/pub/loop1.pdf). Conjecture 1.1, the remarks after it, and the statement on the p-rank of 3-nets (Theorem 4.2, as given in the abstract). Section 3 (Tables 1–5, computed rank sequences).
- [M91b] G. E. Moorhouse, *Codes of nets with translations*, in: Advances in Finite Geometries and Designs, Oxford Univ. Press, 1991, 327–336, [PDF](https://ericmoorhouse.org/pub/james.pdf). Conjecture 1. Its Corollary 4 proves the conjecture for translation nets with an abelian translation group; 𝒩 is not such a net.
- [M93] G. E. Moorhouse, *On codes of Bruck nets and projective planes*, 1993, 237–242, [PDF](https://ericmoorhouse.org/pub/dp.pdf). Main Conjecture (p ∥ n); "any subnet" means omitting one of the k classes.
- [M06] G. E. Moorhouse, *Ranks of nets*, Quasigroups Related Systems 14 (2006) 61–72, [PDF](https://ericmoorhouse.org/pub/qrs.pdf). Prime order only.
- [M10] G. E. Moorhouse, *Codes of nets and projective planes*, Contemp. Math. 523 (2010) 207–216, [PDF](https://ericmoorhouse.org/pub/4nets.pdf). Prime order only.
- [HM-page] G. E. Moorhouse, *The Howard–Myrvold 4-net of order 10*, revised December 2009, [page](https://ericmoorhouse.org/pub/howard_myrvold.html). The revised conjecture is printed there with "<=" where ≥ is meant.
- G. E. Moorhouse, slides [*p-Ranks of nets*](https://ericmoorhouse.org/slides/quasigp.pdf) and [*Projective planes and their substructures*](https://ericmoorhouse.org/slides/planes_and_substructures.pdf) (PDF dated September 2010).
- S. T. Dougherty, *Nets and their codes*, Ph.D. thesis, Lehigh University, 1992 (linked from the [author's list of publications](https://sites.google.com/site/professorstevendougherty/publications)); the sections on the codes of nets and all passages on the conjecture. It restates the conjecture in terms of the code generated by differences of parallel lines, and gives no counterexample. The article with the same title (Des. Codes Cryptogr. 3 (1993) 315–331) was not read.
- C. Bright, A. Keita, B. Stevens, [*Orthogonal Latin squares of order ten with two relations: a SAT investigation*](https://arxiv.org/abs/2509.09633) (2025): the passages on Howard's and Delisle's results, and the count of the nets of rank 34 and 35. It mentions no counterexample of another order.
- R. Peeters, *Ranks and structure of graphs*, Ph.D. thesis, Tilburg University, 1995, [PDF](https://repository.tilburguniversity.edu/bitstreams/9551c403-02b1-4e74-9a1c-4d5775367b9e/download). Introduction and Section 3.2. The article *On the p-ranks of net graphs*, Des. Codes Cryptogr. 5 (1995) 139–153, on which Chapter 3 is based, was read as well: it states the conjecture, gives no counterexample, and its tables concern Desarguesian nets of orders 4, 8, 9 and 16.
- D. Hachenberger, D. Jungnickel, *Translation nets: a survey*, Discrete Math. 106/107 (1992) 231–242. Section 6: it states the original form of the conjecture and gives no counterexample.
- L. Howard, *Nets of order 4m + 2: linear dependence and dimensions of codes*, thesis, University of Victoria, 2009, [record](http://hdl.handle.net/1828/1566). The passages on the conjecture (pp. 112–116, 140–141); full text searched. The Howard–Myrvold net is printed there.
- E. Delisle, *The search for a triple of mutually orthogonal Latin squares of order ten: looking through pairs of dimension thirty-five and less*, thesis, University of Victoria, 2010, [record](http://hdl.handle.net/1828/2964). The passages on the counterexamples; full text searched.
- M. J. Gill, I. M. Wanless, [*Pairs of MOLS of order ten satisfying non-trivial relations*](https://arxiv.org/abs/2204.10996) (2022): searched for ranks and the conjecture; order 10 and p = 2 only.

We also went through the titles of the 52 works that OpenAlex lists as citing [M91a], and searched the text of those that were relevant and freely available. We found no counterexample for an odd prime.

Not read:

- L. Howard, W. Myrvold, *A counterexample to Moorhouse's conjecture on the rank of nets*, Bull. Inst. Combin. Appl. 60 (2010) 101–105. Only the summary in zbMATH, Moorhouse's page and our recomputation were used.
- E. F. Assmus Jr., A. A. Drisko, *Binary codes of odd-order nets*, Des. Codes Cryptogr. 1999. Only the zbMATH review. It concerns p = 2 and odd n, where the rank is always (n − 1)k + 1 by [M91a, Proposition 2.1].
- P. Dukes, L. Howard, *Group divisible designs in MOLS of order ten*, Des. Codes Cryptogr. 71 (2014) 283–291. Only the zbMATH review; order 10 and p = 2.

## Files

- `code/check_net.py`, `code/check_net.out`: the independent check described above and its output.
- `code/check_family.py`, `code/check_family.out`: check of Theorem 4 (all ranks for four rows, orders 2^m p).
- `code/check_extensions.py`, `code/check_extensions.out`: check of Theorem 5 (violating nets that extend, all sets of classes). It imports `check_family.py`.
- `code/check_known_nets.py`, `code/order14_structure.py`, `code/order14_todorov.py` and their `.out` files: the checks of §7. They read the difference matrices and Latin squares from SageMath's `combinat/designs/database.py` (not included here; give its path in the environment variable `SAGE_DATABASE`).
- `code/first_derivation.py`: the program of the first derivation (pure Python; argument p). It builds the net and computes the two ranks.
- `code/group-free/`: the checks of `notes/group-free-form-prime-two-and-order-21.md` (the Howard–Myrvold net, four rows over the non-abelian group of order 21, order 55); `first/` holds the programs of the first derivation, including the SAT search (needs `python-sat`).

Related: [projective-planes-moorhouse-rank-conjecture](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture) (the revised conjecture and the nonexistence of planes of order 4p; nets of order 4p with central translations).

## License

See `LICENSE`.
