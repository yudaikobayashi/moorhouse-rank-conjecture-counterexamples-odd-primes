# 5-nets of order 4p that violate Moorhouse's original rank conjecture, for every prime p ≥ 5

**Theorem 1.** Let p ≥ 5 be a prime and n = 4p. There is a 5-net 𝒩 of order n, with a dihedral group of n central translations, such that

- rank_p 𝒩 = 5n − 8;
- one 4-subnet 𝒩′ has rank_p 𝒩′ = 4n − 3, and the other four have rank 4n − 5.

So rank_p 𝒩 − rank_p 𝒩′ = n − 5 < n − 4 = n − k + 1 for k = 5.

**Theorem 2.** 𝒩 has no transversal (no set of n points that meets every line once). So 𝒩 does not extend to a 6-net, and it does not lie in an affine plane.

## Which conjecture is refuted, and which is not

| form | source | effect of Theorem 1 |
|---|---|---|
| Any k-net N_k of order n, any (k − 1)-subnet N_{k−1}, any prime p with p² ∤ n: rank_p N_k − rank_p N_{k−1} ≥ n − k + 1 | [M91a, Conjecture 1.1], [M91b, Conjecture 1]; for p ∥ n [M93, Main Conjecture] | **False for every prime p ≥ 5**, at n = 4p, k = 5. It was known to be false for p = 2, n = 10, k = 4 (Howard–Myrvold) |
| The same for nets of prime order n = p | [M06, Conjecture 1.2], [M10, Conjecture 1.3] | Not affected |
| The same for nets completable to an affine plane, p ∥ n | revised conjecture, [HM-page], December 2009 | Not affected, by Theorem 2 |

rank_p is the rank over F_p of the point–line incidence matrix. A k-net of order n has n² points and k parallel classes of n lines each; every line has n points, and lines of different classes meet in exactly one point. The conjecture has no restriction on k. The 1991 paper says explicitly that it is posed for any net, "regardless of whether N is completable to an affine plane", and that extendability is not relevant to it. Since n = 4p and p is odd, p ∥ n. So 𝒩 satisfies every assumption of the original form.

The weaker bound obtained by adding up the conjectured inequalities, rank_p 𝒩 ≥ kn − k(k − 1)/2, holds for 𝒩 (8 ≤ 10). It also holds for the Howard–Myrvold net, with equality (6 = 6). Only the step from 𝒩′ to 𝒩 fails. The case p = 3 stays open here.

**Relation to known counterexamples.** Moorhouse's page and his slides of September 2010 call the Howard–Myrvold 4-net of order 10 (p = 2) the first known counterexample. That net does not extend to a 5-net. We found no counterexample for an odd prime in the sources listed at the end. Several relevant papers were not accessible to us, so this is not a claim of priority.

Status: hand proofs below. The nets were also built and checked by computer for p = 5, 7, 11, 13. Derivations and programs were made by AI (Claude, Anthropic). Not peer reviewed, not formalised.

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

In particular the difference matrix has no fifth row. The argument does not depend on the k_i and λ_i: it applies to every 5-net of this shape. So for these nets Theorem 1 cannot say anything about the revised conjecture. We do not know whether other 5-nets that violate the original conjecture extend further.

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

## Literature

Read for this note (the statements of the conjecture and what is said about counterexamples):

- [M91a] G. E. Moorhouse, *Bruck nets, codes, and characters of loops*, Des. Codes Cryptogr. 1 (1991) 7–29, [author's version](https://ericmoorhouse.org/pub/loop1.pdf). Conjecture 1.1, the remarks after it, and the statement on the p-rank of 3-nets (Theorem 4.2, as given in the abstract).
- [M91b] G. E. Moorhouse, *Codes of nets with translations*, in: Advances in Finite Geometries and Designs, Oxford Univ. Press, 1991, 327–336, [PDF](https://ericmoorhouse.org/pub/james.pdf). Conjecture 1. Its Corollary 4 proves the conjecture for translation nets with an abelian translation group; 𝒩 is not such a net.
- [M93] G. E. Moorhouse, *On codes of Bruck nets and projective planes*, 1993, 237–242, [PDF](https://ericmoorhouse.org/pub/dp.pdf). Main Conjecture (p ∥ n); "any subnet" means omitting one of the k classes.
- [M06] G. E. Moorhouse, *Ranks of nets*, Quasigroups Related Systems 14 (2006) 61–72, [PDF](https://ericmoorhouse.org/pub/qrs.pdf). Prime order only.
- [M10] G. E. Moorhouse, *Codes of nets and projective planes*, Contemp. Math. 523 (2010) 207–216, [PDF](https://ericmoorhouse.org/pub/4nets.pdf). Prime order only.
- [HM-page] G. E. Moorhouse, *The Howard–Myrvold 4-net of order 10*, revised December 2009, [page](https://ericmoorhouse.org/pub/howard_myrvold.html). The revised conjecture is printed there with "<=" where ≥ is meant.
- G. E. Moorhouse, slides [*p-Ranks of nets*](https://ericmoorhouse.org/slides/quasigp.pdf) and [*Projective planes and their substructures*](https://ericmoorhouse.org/slides/planes_and_substructures.pdf) (PDF dated September 2010).
- [Orthogonal Latin squares of order ten with two relations](https://arxiv.org/abs/2509.09633) (2025), the passages on nets and on Howard's work. It cites Howard–Myrvold and mentions no other counterexample.

We also looked through the titles of the 52 works that OpenAlex lists as citing [M91a]. No title suggests a counterexample for an odd prime.

Not read:

- L. Howard, W. Myrvold, *A counterexample to Moorhouse's conjecture on the rank of nets*, Bull. Inst. Combin. Appl. 60 (2010) 101–105 (used only through Moorhouse's page and our recomputation).
- L. Howard, *Nets of order 4m + 2: linear dependence and dimensions of codes*, thesis, University of Victoria, 2009 (the repository refused access).
- R. Peeters, *On the p-ranks of net graphs*, 1995 (not accessible).
- S. T. Dougherty, *Nets and their codes*, 1993; E. F. Assmus Jr., A. A. Drisko, *Binary codes of odd-order nets*, 1999; P. Dukes, L. Howard, *Group divisible designs in MOLS of order ten*, 2014.

## Files

- `code/check_net.py`, `code/check_net.out`: the independent check described above and its output.
- `code/first_derivation.py`: the program of the first derivation (pure Python; argument p). It builds the net and computes the two ranks.

Related: [projective-planes-moorhouse-rank-conjecture](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture) (the revised conjecture and the nonexistence of planes of order 4p; nets of order 4p with central translations).

## License

See `LICENSE`.
