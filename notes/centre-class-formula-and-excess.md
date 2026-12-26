# The centre class of a difference-matrix net: an exact formula for Moorhouse's inequality, and failures by any amount

**Status.** Not peer reviewed, not formalised. Proofs by hand, below. Derivations and programs were made by AI (Claude, Anthropic). This is the third version: every statement of the first version was derived again line by line, independently, twice (second and third pass), and the order-63 example and Theorems 1–3 were recomputed twice with programs written from the definitions only (§8). The corrections are listed in §9. A short literature search is reported in §10; we do not claim priority.

The note continues the README of *moorhouse-rank-conjecture-counterexamples-odd-primes* (cited as [CE]) and the notes `nets-with-central-translations-order-4p.md` (CT), `normal-p-complements-and-the-centre-class.md` (CN) and `stages-of-the-dihedral-family-and-the-top-stage.md` (VS). Its numbering is its own.

## 0. Results

p is a prime, F = F_p, G a group of order n, K a set of r ≥ 1 rows of a difference matrix over G, ∞ the centre class, d(·) the dimension of the space of F-relations, so rank_p = (number of classes)·n − d. *Stage* (K′, i): d(K′) − d(K′ ∖ i) ≤ |K′| − 1; this is Moorhouse's inequality rank_p K′ − rank_p(K′ ∖ i) ≥ n − |K′| + 1 [M91a, Conjecture 1.1], posed there for every net and every prime p with p² ∤ n. The *excess* is the left side minus the right side.

| | statement |
|---|---|
| Theorem 1 | Any G, any p: d(K ∪ ∞) = d(K) + 1 + dim H¹(G, N_K). |
| Theorem 2 | G = Z_p ⋊ H, p ∤ \|H\|, H acting on Z_p through a character θ of order d. Formulas for d(K ∪ ∞) − d(K) and for every increment. Consequently: stage (K ∪ ∞, i) holds ⇔ 1 + w′ + dim W_1° + Σ_{a≢0} dim W_a ≤ r, where W_a is the space of i-components of the relations of K that are θ^a-semi-invariant under H. For d ≥ 2 the H-invariant relations do not count, and the θ-semi-invariant ones count twice (the second time only those of degree ≤ p − 2). |
| Theorem 3 | The centre class costs c = inc_{T∪∞}(i) − inc_T(i) with 0 ≤ c ≤ d. If the stage (K, i) of the rows holds, the excess e of (K ∪ ∞, i) is ≤ d − 1, and e ≥ 1 needs r ≥ 2 + (e+1)(e+2)/2 rows if e ≤ d − 2, and r ≥ 1 + d(d+1)/2 if e = d − 1. For d = 1 (G = Z_p × H) this is the corresponding case of Theorem CN1. |
| Theorem 4 | For every d ≥ 2 there are nets with p ∥ n in which the inequality fails by at least d − 1, with r = 1 + d(d+1)/2 rows. Theorem 4′ gives the bound for any number of rows and explicit points. |
| Example | d = 3: an 8-net of order 63 = 9·7 over Z_7 ⋊ F_9 with rank_7 = 486, and a 7-subnet of rank 432: difference 54, conjectured ≥ 56. Recomputed independently; explicit tables in `order63_net_tables.txt`. |
| Proposition B | Any net: inc_T(i) = n − rank of the i-profiles of the functions orthogonal to the lines of T; transversals give upper bounds. |
| Corollary C | A (C, ℓ)-transitive plane of order n, p ∥ n, satisfies all stages ⇔ its elation group has a normal p-complement and all sets of classes ≠ C satisfy their stages. |

What is **not** obtained: a condition on the group alone that decides all stages (the stages of sets of rows without ∞ remain; for G = Z_p they are Moorhouse's conjecture for prime order), groups whose Sylow p-subgroup is not normal (only Theorem 1), and any statement that a violating net cannot lie in a plane.

Facts about the original conjecture for arbitrary nets obtained here, **all for odd p with p ∥ n**:
- the inequality can fail by more than 1: by 2 (order 63, checked on the incidence matrix), by at least 3 (order 3328 = 256·13), by at least 4 (order 775 = 25·31), by at least d − 1 in general;
- it fails for a net with an even number of classes: the 8-net of order 63 (incidence matrix); also a 10-net of order 3328 by Theorem 4′;
- it fails for nets of odd order: order 63, with k = 7 and k = 8 classes.

For p = 2 the first two phenomena were known: the Howard–Myrvold net has k = 4 classes, and the 6-net of order 14 of [CE, §7.1] fails at stage 6 with p = 2 ∥ 14 and excess 9 − 4 = 5. (VS assumes p odd throughout, so its remark in §7 that no excess larger than 1 is known concerns odd p only.) The third cannot occur for p = 2: for odd n the conjecture is not posed with p = 2, as 2 ∤ n.

## 1. Setting

Rows are maps u_i : X → G (|X| = n) such that x ↦ u_l(x)^{−1}u_i(x) is a bijection X → G for i ≠ l. Points: (x, y) ∈ X × G. The line of (x, y) in class i has the label y u_i(x); its line in class ∞ is x. A relation of K is a family f = (f_i)_{i∈K}, f_i : G → F, with Σ_i f_i(y u_i(x)) = 0 for all x, y; N_K is the space of relations, d(K) = dim N_K. M = (F^G)^K carries the left action (ρ(g)f)_i(y) = f_i(g^{−1}y), and N_K is a submodule.

A relation of K ∪ ∞ is a pair (f, f_∞) with Σ_i f_i(y u_i(x)) + f_∞(x) = 0; f determines f_∞, and f occurs iff S_x(y) := Σ_i f_i(y u_i(x)) does not depend on y. Since ρ(g)f − f has the sums S_x(g^{−1}y) − S_x(y), this gives d(K ∪ ∞) = dim Ñ_K with

Ñ_K = {f ∈ M : ρ(g)f − f ∈ N_K for all g ∈ G} ⊇ N_K.

For i ∈ K put T = K ∖ {i}, π(f) = f_i. The kernels of π on N_K and Ñ_K are N_T and Ñ_T, so inc_T(i) := d(K) − d(T) = dim π(N_K) and inc_{T∪∞}(i) := d(K ∪ ∞) − d(T ∪ ∞) = dim π(Ñ_K). The stage (K, i) is inc_T(i) ≤ r − 1, the stage (K ∪ ∞, i) is inc_{T∪∞}(i) ≤ r, and the stage (K ∪ ∞, ∞) is d(K ∪ ∞) − d(K) ≤ r.

## 2. The centre class and H¹

**Theorem 1.** For every group G of order n, every prime p and every set K of r ≥ 1 rows,

d(K ∪ ∞) = d(K) + 1 + dim H¹(G, N_K).

For r ≥ 2 and i ∈ K: c_K(i) := inc_{T∪∞}(i) − inc_T(i) = dim H¹(G, N_K) − dim H¹(G, N_T), and 0 ≤ c_K(i) ≤ dim H¹(G, π(N_K)).

*Proof.* Ñ_K / N_K = (M/N_K)^G by definition. M is a free F[G]-module of rank r, so H¹(G, M) = 0, and M^G is the space of constant families, of dimension r. N_K^G is the space of constant relations (c_i) with Σ c_i = 0, of dimension r − 1. The exact sequence 0 → N_K^G → M^G → (M/N_K)^G → H¹(G, N_K) → H¹(G, M) = 0 gives dim Ñ_K = d(K) + r − (r − 1) + dim H¹(G, N_K).

For the second statement apply the formula to K and to T (T ≠ ∅ as r ≥ 2) and subtract. The sequence 0 → N_T → N_K → π(N_K) → 0 is exact. π(N_K)^G consists of constant functions and contains the constants, since (1, −1, 0, …) placed at i and another row is a constant relation; so N_K^G → π(N_K)^G is onto, and the long exact sequence gives 0 → H¹(G, N_T) → H¹(G, N_K) → H¹(G, π(N_K)). ∎

So the stage (K ∪ ∞, ∞) is dim H¹(G, N_K) ≤ r − 1. If p ∤ n, then H¹ = 0: the increment of ∞ is exactly 1, and c_K(i) = 0 at every row.

## 3. Groups with a normal Sylow subgroup of order p

From now on G = P ⋊ H, P = ⟨τ⟩ of order p, p ∤ |H|, and h^{−1}τh = τ^{θ(h)} with a homomorphism θ : H → F^* of order d (so d | p − 1; H need not be abelian). Elements are written hτ^z, and (hτ^z)(h′τ^{z′}) = hh′τ^{θ(h′)z + z′}. C = ker θ centralises P and is normal in H, hence normal in G. d = 1 means G = P × H, i.e. G has a normal p-complement. Write u_i(x) = h_i(x) τ^{b_i(x)} and θ_i(x) = θ(h_i(x)).

For a mod d let Λ_a(K) be the space of the relations of K with f_i(hg) = θ(h)^a f_i(g) for all h ∈ H, i ∈ K. Such a function is f(hτ^z) = θ(h)^a φ(z), with φ written as a polynomial of degree ≤ p − 1, and since (hτ^z)u_i(x) = h h_i τ^{θ_i z + b_i},

Λ_a(K) = {(φ_i) : Σ_i θ_i(x)^a φ_i(θ_i(x) z + b_i(x)) = 0 for all x ∈ X, z ∈ F}.

Let N_K′ = {f ∈ N_K : e_C f = 0} with e_C = |C|^{−1}Σ_{c∈C} ρ(c); let Λ_1°(K) be the subspace of Λ_1(K) of the tuples all of whose components have degree ≤ p − 2 (equivalently Σ_{z∈F} φ_l(z) = 0 for every l ∈ K; for d = 1, Λ_1 = Λ_0); and

W_a = π(Λ_a(K)), W_1° = π(Λ_1°(K)), w′ = dim π(N_K′).

Note that W_1° is the image of tuples with *all* components of degree ≤ p − 2; it can be smaller than W_1 ∩ {degree ≤ p − 2}.

**Theorem 2.** (1) N_K = N_K′ ⊕ ⊕_{a mod d} Λ_a(K), and differentiation ∂ (componentwise) maps Λ_a(K) into Λ_{a+1}(K).
(2) d(K ∪ ∞) − d(K) = r + dim Λ_1°(K) − dim Λ_0(K).
(3) inc_T(i) = w′ + Σ_a dim W_a and inc_{T∪∞}(i) = w′ + 1 + dim W_1° + Σ_{a≢0} dim W_a (r ≥ 2).
(4) Stage (K ∪ ∞, i) holds if and only if 1 + w′ + dim W_1° + Σ_{a≢0} dim W_a ≤ r. Stage (K ∪ ∞, ∞) holds if and only if dim Λ_1°(K) ≤ dim Λ_0(K).

*Proof.* (1) Σ_{c∈C} c is central in F[G] because C is normal, so e_C is a central idempotent and N_K = N_K′ ⊕ e_C N_K. Left translation by h on left-C-invariant functions depends only on hC, and H/C ≅ μ_d ⊂ F^* is cyclic of order d with d | p − 1, so it acts diagonalisably with the eigencharacters θ^a; the eigenspaces in e_C N_K are the Λ_a(K). For fixed x the sum in the definition of Λ_a is a polynomial in z of degree ≤ p − 1 that vanishes on F, hence the zero polynomial, and its derivative Σ_i θ_i^{a+1} φ_i′(θ_i z + b_i) vanishes too.

(2), (3) Ñ_K is ρ(G)-stable, so it is the direct sum of its parts under the same projections. If f ∈ Ñ_K then f − e_C f = −|C|^{−1}Σ_c(ρ(c)f − f) ∈ N_K, so (1 − e_C)Ñ_K = N_K′. For a ≢ 0 and f in the θ^a-part of e_C Ñ_K choose h with θ(h)^a ≠ 1; then ρ(h)f − f = (θ(h)^{−a} − 1)f ∈ N_K, so f ∈ Λ_a(K). The θ^0-part Λ̃_0(K) consists of the tuples (φ_i) for which S_x(z) = Σ_i φ_i(θ_i z + b_i) does not depend on z (it never depends on h). S_x has degree ≤ p − 1, so this means S_x′ = Σ_i θ_i φ_i′(θ_i z + b_i) = 0, i.e. (φ_i′) ∈ Λ_1(K). Conversely every element of Λ_1°(K) is ∂ of a tuple (integrate each component, degree ≤ p − 2), and that tuple lies in Λ̃_0(K). So ∂ maps Λ̃_0(K) onto Λ_1°(K) with kernel the constant tuples: dim Λ̃_0 = r + dim Λ_1°. This gives (2):

d(K ∪ ∞) = dim N_K′ + Σ_{a≢0} dim Λ_a + r + dim Λ_1°, d(K) = dim N_K′ + Σ_a dim Λ_a.

All projections act componentwise, so they commute with π, and π of each sum is the direct sum of the images. It remains to find π(Λ̃_0(K)) = {φ : φ′ ∈ W_1°}. If f ∈ Λ̃_0 then π(f)′ = π(∂f) ∈ W_1°. If φ′ = π(g) with g ∈ Λ_1°, take f ∈ Λ̃_0 with ∂f = g; φ − π(f) is a constant, and the tuple with that constant at i and 0 elsewhere lies in Λ̃_0. As ∂ maps {φ : φ′ ∈ W_1°} onto W_1° with kernel the constants, dim π(Λ̃_0) = 1 + dim W_1°.
(4) is (2) and (3) with the bounds of §1. ∎

The "criterion" (4) is an identity between the increment and these spaces; it is not a condition on G alone.

**Theorem 3.** Let r ≥ 2, c = c_K(i) and w = dim W_0.
(a) c = 1 + dim W_1° − w, w ≥ 1, and 0 ≤ c ≤ d.
(b) inc_T(i) ≥ w′ + w + Σ_{a=1}^{d−1} max(w + c − a, 0).
(c) Suppose the stage (K, i) holds, and let e be the excess of (K ∪ ∞, i). Then e ≤ c − 1 ≤ d − 1. If e ≥ 1, then d ≥ 2 and r ≥ 2 + Σ_{a=1}^{d−1} max(e + 2 − a, 0), i.e. r ≥ 2 + (e+1)(e+2)/2 if e ≤ d − 2, and r ≥ 1 + d(d+1)/2 if e = d − 1.

*Proof.* (a) The formula for c is Theorem 2(3). W_0 contains the constants (r ≥ 2), so w ≥ 1. ∂ has kernel the constants on polynomials of degree ≤ p − 1, and ∂^j has a kernel of dimension j on polynomials of degree ≤ p − 2 (j ≤ p − 2). ∂Λ_0 ⊂ Λ_1°, as ∂ lowers every degree to ≤ p − 2; hence ∂W_0 ⊂ W_1° and dim W_1° ≥ w − 1, i.e. c ≥ 0. By Theorem 2(1), ∂^{a−1}Λ_1° ⊂ Λ_a for 1 ≤ a ≤ d (indices mod d, Λ_d = Λ_0), so dim W_a ≥ dim W_1° − (a − 1) = w + c − a; for a = d (d − 1 ≤ p − 2) this says w ≥ w + c − d, i.e. c ≤ d.
(b) Sum the last inequality over 1 ≤ a ≤ d − 1 and use Theorem 2(3).
(c) e = inc_T(i) + c − r ≤ (r − 1) + c − r = c − 1. If e ≥ 1 then c ≥ e + 1 ≥ 2, so d ≥ 2, and by (b) with w ≥ 1, r − 1 ≥ inc_T(i) ≥ 1 + Σ_{a=1}^{d−1} max(e + 2 − a, 0). The sum is (e+1)(e+2)/2 if e + 1 ≤ d − 1 and d(d+1)/2 − 1 if e = d − 1. ∎

**Consequences.**

- *d = 1 (normal p-complement of this form).* c ≤ 1: the case of Theorem CN1 for these groups (CN1 itself holds for every normal p-complement).
- *d = 2* (for instance Z_p ⋊ Z_2^m with the action by inversion, [CE]). If the stage (K, i) holds, the excess of (K ∪ ∞, i) is at most 1, and a failure needs r ≥ 4. In the family of [CE, §6.1], w′ = 0 ([CE, Theorem 3(1)]: only the characters 1, ε of E occur) and W_1° = W_1 (all degrees ≤ r − 2 < p − 1), so inc_{T∪∞}(i) = 1 + 2 dim W_1 is odd. *If* the rows-only stages hold in the family (VS2(3), derived once in that note and not re-derived here), then in that family the excess is at most 1 at every stage of the form (K ∪ ∞, row), and no such stage with an even number r + 1 of classes fails (an odd increment ≥ r + 1 would be ≥ r + 2, an excess 2). The stages (K ∪ ∞, ∞) hold by [CE, Theorem 3(3)].
- *d ≥ 3.* Under the hypothesis of Theorem 3(c): an excess 1 needs r ≥ 5, an excess 2 needs r ≥ 7 (d = 3) or r ≥ 8 (d ≥ 4).
- *5-nets (four rows and ∞).* If the stage of the four rows holds, the stage (K ∪ ∞, row) can fail only if d = 2.

The earlier fragments are special cases: d = 1 (CN1, CT1); d = 2 with independent sign rows ([CE, §2(C)], VS1(1): the increment 1 + 2 dim π(Λ_ε)); abelian groups (d = 1).

## 4. Failures by d − 1

Let R be a finite commutative ring, E = (R, +), θ : E → F^* a character of order d ≥ 2 (so d | p − 1), p ∤ |R|, and G = Z_p ⋊ E = {eτ^z} with e^{−1}τe = τ^{θ(e)}, n = |R|·p (so p ∥ n). Let μ_0, …, μ_{r−1} ∈ R with all differences units, λ_0, …, λ_{r−1} ∈ F pairwise distinct (so r ≤ p), k_i : R → F, X = R × F, and

u_i(j, ω) = (μ_i j) τ^{θ_i(j)(λ_i ω + k_i(j))}, θ_i(j) = θ(μ_i j).

With β_i = λ_i ω + k_i(j) one gets u_l^{−1}u_i = ((μ_i − μ_l)j) τ^{θ_i(β_i − β_l)} (use τ^b e = eτ^{θ(e)b} and θ((μ_i − μ_l)j) = θ_i/θ_l). The E-part determines j because μ_i − μ_l is a unit, and then the exponent determines ω because λ_i ≠ λ_l; so this is a difference matrix, and

Λ_a(K) = {(φ_i) : Σ_i θ_i(j)^a φ_i(θ_i(j)(z + λ_i ω + k_i(j))) = 0 for all j, z, ω}.

Rings: R = F_q with q a power of a prime d; a Galois ring GR(ℓ^s, m) with d = ℓ^s and the μ_i in its Teichmüller set (ℓ^m elements, pairwise differences units); or a product of such rings (choose r distinct Teichmüller elements in each factor), with θ the product of characters of orders ℓ^s, so that d is any integer. [CE, §6.1] is R = F_{2^m}, d = 2.

**Theorem 4′ (any number of rows).** Let d ≥ 2, λ_0 = 0, k_0 = 0, k_i = t_i θ_0^{−1} (i ≥ 1) with points (λ_i, t_i) ∈ F*×F, i = 1, …, r − 1. For 1 ≤ k ≤ d − 1 let Z_k be the space of c ∈ F^{r−1} with Σ_i c_i λ_i^β t_i^γ = 0 for all β ≥ 1, β + γ ≤ k, and g_k the rank of the map c ↦ (Σ_i c_i t_i^γ)_{γ=0,…,k} on Z_k. Then, for K = {0, …, r − 1} and the row 0,

inc_{T∪∞}(0) ≥ 1 + Σ_{k=1}^{d−1} g_k + g_{d−1}.

*Proof.* Let c ∈ Z_k, A_γ = Σ_{i≥1} c_i t_i^γ, φ_i = c_i T^k for i ≥ 1, φ_0 = −Σ_{α=0}^{k} C(k, α) A_{k−α} T^α, and a ≡ −k (mod d). With ψ = θ_0(j)^{−1} and s_i = z + λ_i ω + t_i ψ we have θ_i^a φ_i(θ_i s_i) = c_i s_i^k (θ_i^{a+k} = 1) and θ_0^a φ_0(θ_0 z) = −Σ_α C(k, α) A_{k−α} ψ^{k−α} z^α (θ_0^{a+α} = ψ^{k−α}). In Σ_{i≥1} c_i s_i^k the monomials containing ω have coefficients that are multiples of Σ_i c_i λ_i^β t_i^γ with β ≥ 1, β + γ ≤ k, which vanish; the monomials without ω are Σ_α C(k, α) A_{k−α} ψ^{k−α} z^α, which the row 0 cancels. All degrees are ≤ k < p, so this is an identity and (φ_i) ∈ Λ_{−k}(K). Since C(k, α) ≠ 0 in F, the components φ_0 obtained span a space of dimension g_k; so dim W_{−k} ≥ g_k. For k = d − 1, a ≡ 1 and all degrees are ≤ d − 1 ≤ p − 2, so dim W_1° ≥ g_{d−1}. The residues −1, …, −(d − 1) are the d − 1 non-zero residues mod d, each once. Now use Theorem 2(3) (w′ ≥ 0). ∎

**Theorem 4.** Let d ≥ 2 and r = 1 + d(d+1)/2. If the square matrix (λ_i^β t_i^γ)_{i; β+γ≤d−1} (r − 1 points, d(d+1)/2 monomials) is invertible, then g_k = k + 1 for all k, and

d(K ∪ ∞) − d((K ∖ 0) ∪ ∞) ≥ r + d − 1,

so rank_p(K ∪ ∞) − rank_p((K ∖ 0) ∪ ∞) ≤ n − r − (d − 1), while the conjecture for this (r + 1)-net asks for ≥ n − r: it fails by at least d − 1. Such points exist if p ≥ d² − d + 2; together with a ring R as above having r suitable μ_i, and a prime p ≡ 1 (mod d) (Dirichlet), this gives examples for every d.

*Proof.* The columns of an invertible matrix are independent, so on the subspace Z_k cut out by the columns with β ≥ 1, β + γ ≤ k the k + 1 functionals given by the columns (0, γ), γ ≤ k, remain independent: g_k = k + 1. Theorem 4′ gives 1 + Σ_{k=1}^{d−1}(k + 1) + d = d + d(d+1)/2 = r + d − 1. *Points.* Take t_i = λ_i^d. The monomials become λ^{β+dγ}; the exponents are distinct (β < d) and ≤ d² − d. The determinant is a non-zero polynomial (a generalised Vandermonde determinant with distinct exponents) of degree ≤ d² − d ≤ p − 2 in each variable, so it does not vanish on all of (F^*)^{r−1}; at a point where it is non-zero the λ_i are distinct and non-zero, hence distinct from λ_0 = 0. Finally d² − d + 2 ≥ r, so r ≤ p. ∎

Remarks. (i) The proof exhibits relations; it needs no independence hypothesis on character rows and no upper bound for any relation space. (ii) Let ρ_k be the rank of the (r − 1) × C(k + 2, 2) matrix (λ_i^β t_i^γ)_{i; β+γ≤k} (ρ_{−1} = 0, ρ_0 = 1). Then g_k = ρ_k − ρ_{k−1}, and the bound of Theorem 4′ is 2ρ_{d−1} − ρ_{d−2}. (Z_k is the annihilator of the columns with β ≥ 1, β + γ ≤ k; these are λ times the columns of total degree ≤ k − 1, so they have rank ρ_{k−1} as all λ_i ≠ 0; the kernel of c ↦ (Σ c_i t_i^γ)_γ on Z_k is the annihilator of all columns of degree ≤ k. So g_k = (r − 1 − ρ_{k−1}) − (r − 1 − ρ_k).) For points in general position, i.e. ρ_k = min(r − 1, C(k + 2, 2)) for k ≤ d − 1, this gives g_k = max(0, min(k + 1, r − 1 − C(k + 1, 2))). For d = 2 the bound exceeds r only at r = 4 ([CE, Theorem 4]); for d = 3 at r = 6, 7, 8 (excess ≥ 1, 2, 1); for d = 4 at r = 9, …, 13 (excess ≥ 1, 2, 3, 2, 1). (iii) The excess in Theorem 4 is *exactly* d − 1, and r = 1 + d(d+1)/2 is the least number of rows for it, **provided** the rows-only stage (K, 0) holds (Theorem 3(c)). Theorem 4 does not prove that hypothesis; it holds in every case computed (§8). Without it Theorem 4 gives "at least d − 1".

**Explicit instances** (points found by `thm4_points.py`; the bound of Theorem 4′ is computed exactly for these points, so the statements are proved, not sampled):

| d | R | p | n | rows r | classes | excess at (K ∪ ∞, 0) |
|---|---|---|---|---|---|---|
| 3 | F_9 | 7 | 63 | 7 | 8 | ≥ 2 (= 2, incidence matrix, §5) |
| 3 | F_9 | 13 | 117 | 7 | 8 | ≥ 2 |
| 4 | GR(4, 4) | 13 | 3328 | 9 | 10 | ≥ 1 |
| 4 | GR(4, 4) | 13 | 3328 | 11 | 12 | ≥ 3 |
| 5 | F_25 | 31 | 775 | 16 | 17 | ≥ 4 |

(For n = 3328, p = 13 < d² − d + 2 = 14, so the choice t_i = λ_i^d of the existence proof is not available; random points were used and checked.) The values of λ_i and t_i are printed in `thm4_points.out`.

## 5. The example of order 63

R = F_9 = F_3[i]/(i² + 1), θ(a + bi) = 2^a ∈ F_7^* (order 3), G = Z_7 ⋊ F_9 ≅ Z_3 × (Z_7 ⋊ Z_3), the kernel {bi} of θ acting trivially. μ = (1, 0, i, 1 + i, 2 + i, 2i, 1 + 2i), λ = (0, 1, …, 6), t = (0, 0, 0, 0, 1, 1, 2), k_i = t_i θ(j)^{−1}. The six points (λ_i, t_i), i = 1, …, 6, satisfy the hypothesis of Theorem 4 (the 6 × 6 matrix has rank 6 over F_7). So the 8-net (rows 0, …, 6 and ∞) has an excess ≥ 2 at (K ∪ ∞, 0) by Theorem 4; the computation gives exactly 2:

- n = 63 = 9·7, so p = 7 ∥ n and p² ∤ n: the original conjecture applies (to every net and every subnet obtained by omitting one class).
- The difference-matrix property and the net axioms (every two lines of different classes meet in exactly one point, for all 28 pairs of classes) hold.
- rank_7 of the 8-net is 486 = 8n − 18; without the row 0 the rank is 432; 486 − 432 = 54 < 56 = n − 8 + 1.
- The six 7-subnets consisting of ∞, the row 0 and five other rows have rank 427, and 371 without the row 0: 56 < 57.
- Among all 1016 pairs (set of classes, omitted class) of the 255 sets of classes, these seven are the only violations. The order is odd and the number of classes, 8, is even.

The file `order63_net_tables.txt` gives the encoding of G (multiplication table) and the 7 × 63 difference matrix, so that the net can be rebuilt without any program of this note. The net has 8 classes: the 7 rows and the centre class ∞ (the line of (x, y) in ∞ is x).

Whether the 8-net lies in an affine plane is not known; see §7.

## 6. Any net: profiles of null functions and transversals

Let T be a set of k − 1 classes of a net of order n, i another class, C_T the span of the lines of T in F^{points}, and for a function g on the points let σ_i(g) ∈ F^{X_i} be its vector of sums over the lines of i.

**Proposition B.** (1) inc_T(i) = dim(C_T ∩ C_i) = n − dim σ_i(C_T^⊥). So the stage (T ∪ i, i) fails if and only if the i-profiles of the functions with sum 0 over every line of T span a space of dimension ≤ n − k.
(2) If t, t′ are transversals of T (sets of n points meeting every line of T once), every i-component w of a relation of T ∪ i satisfies Σ_{P∈t} w(L_i(P)) = Σ_{P∈t′} w(L_i(P)). So inc_T(i) ≤ n − dim⟨σ_i(1_t) − σ_i(1_{t′})⟩, over all pairs of transversals of T.

*Proof.* (1) dim C_{T∪i} = dim C_T + n − dim(C_T ∩ C_i), and d = (number of lines) − dim C. The functions w with w ∘ L_i ∈ C_T form π(N_{T∪i}) ≅ C_T ∩ C_i. The annihilator of C_T ∩ C_i in C_i^* is the image of C_T^⊥ + C_i^⊥, i.e. of C_T^⊥, and g ∈ F^{points} acts on C_i ≅ F^{X_i} through σ_i(g). (2) 1_t − 1_{t′} ∈ C_T^⊥. ∎

This is a reformulation, not a combinatorial characterisation. For the Howard–Myrvold net (n = 10, p = 2, k = 4) the first derivation computed that, for each class i, the differences of the transversal profiles of the 3-subnet span a space of dimension exactly 6 = n − 4, so the failure is seen by transversals alone (`hm_structure.py`; not recomputed in the second pass). Theorems 1 and 2 are the form the criterion takes when a group acts: there the failures come from H¹, and they need d ≥ 2 (Theorem 3).

## 7. Planes

**Corollary C.** Let 𝒜 be the affine plane of a (C, ℓ)-transitive projective plane of order n, p ∥ n, with elation group G (order n). Then all stages hold in 𝒜 if and only if (i) G has a normal p-complement and (ii) every set of classes not containing the class ∞ of the lines through C satisfies its stages.

*Proof.* The n classes other than ∞ are the rows of a difference matrix over G (as in VS §5). If G has no normal p-complement, it has no normal subgroup of index p (p ∥ n, so the two are the same), and the top stage fails by VS4. If (i) and (ii) hold, Corollary CN1.1 gives the stages of all subnets containing ∞, and (ii) gives the others. ∎

So inside (C, ℓ)-transitive planes the mechanism of this note cannot produce a failure once the top stage holds.

What cannot be said. A net K ∪ ∞ of a difference matrix can lie in a plane on which G does not act, and then nothing above applies. If a pair (T ∪ i, i) with excess e > 0 lies in a plane, the complementary pair has deficiency e (VS3(1)); this is no contradiction. For the nets of §4 with r = |R| ≤ p rows (then every non-zero element of R is a difference of two μ_i, so R is a field F_q, and the lines map onto the q + 1 parallel classes of AG(2, q)) the counting argument of [CE, Corollary 6(3)] shows that there is no transversal; for r < |R|, e.g. the 8-net of order 63, it does not apply. We cannot decide whether the nets of [CE, §6] or of §4 lie in an affine plane.

## 8. Computations

### 8.0 Third pass (programs in `second/`, written without importing or reading the programs of 8.1; one thread, about two minutes in all)

- `lin2.py`: elimination, rank and null space over F_p (with a self-test). `mynet.py`: the groups Z_p ⋊ E (associativity, θ a homomorphism and h^{−1}τh = τ^{θ(h)} checked), rows, nets, Λ_a(K) and Λ_1°(K) from their defining equations, N_K′ = (1 − e_C)N_K, and dim H¹(G, N_K) as dim Z¹ − dim B¹ from crossed homomorphisms on generators of G (not through P or H).
- `net63_tables.py` → `net63_tables.out`: reads only `order63_net_tables.txt`; checks that the table is a group, the difference-matrix property, and the net axioms directly (each class partitions the 3969 points into 63 lines of 63 points; for each of the 28 pairs of classes every pair of lines meets in exactly one point). Ranks over F_7 from the incidence matrices: 486 (8-net), 432 (without row 0), 427 and 371 ({0, …, 5, ∞} and {1, …, 5, ∞}), 427 (the seven rows). Differences 54 < 56 and 56 < 57.
- `net63_build.py` → `net63_build.out`: builds the net from §5, finds it equal to the tables, recomputes all 255 relation dimensions (dim N = 18 for the 8-net; six of them also from their own incidence matrices) and all 1016 pairs: exactly the seven violations of §5. The 6 × 6 matrix of Theorem 4 has rank 6, g_1 = 2, g_2 = 3, bound 9. Theorems 1, 2(1)–(3), 3(a)–(c) on all 120 sets of ≥ 2 rows and 441 pairs: no mismatch; c takes the values 0, 1, 2, 3 and dim H¹ the values 0, 1, 2, 3.
- `thm2_small.py` → `thm2_small.out`: the same checks, with every d(S) also computed from its own incidence matrix, on the nets of [CE, §6.3] of orders 20 and 28 and three other dihedral nets of each of these orders (d = 2), on nets over Z_7 ⋊ Z_3 and Z_13 ⋊ Z_3 (d = 3; family rows and searched rows, at most three rows) and over Z_21, Z_39 (d = 1, controls). No mismatch in 139 sets K and 335 pairs (K, i).
- `thm4_rho.py` → `thm4_rho.out`: g_k = ρ_k − ρ_{k−1} (Remark (ii)) on 300 random point sets, and the bounds of the explicit instances of §4 (9, 14, 10, 20, 9; excess ≥ 2, 3, 1, 4, 2).

Limits: again w′ = 0 in every computed net; the nets of order 21 and 39 with d = 3 have only three rows (the three family rows admit no fourth, §7, and the row search found no fourth row within its limits), so there c = 0 throughout; d = 3 with many rows is tested only on the order-63 net.

### 8.1 Second pass (programs written from the definitions; one thread, about one minute in all)

- `gf.py`: row reduction, rank and null space over F_p. `netlib.py`: the groups Z_p ⋊ H (H additive, multiplication table checked for associativity and for h^{−1}τh = τ^{θ(h)}), difference matrices, nets, incidence matrices.
- `order63.py` → `order63.out`, `order63_net_tables.txt`: the net of §5 from its definition; net axioms; rank of the 3969 × 504 incidence matrix by elimination; ranks of all 255 sets of classes as ranks of column sets of a row basis of the incidence matrix (four of them also from their own incidence matrices); all 1016 pairs tested. Result as in §5.
- `thm2check.py` → `thm2check.out`: for every set K of ≥ 2 rows and every i ∈ K, the increments from ranks of incidence matrices compared with Theorem 2(2), (3) computed from the kernel N_K, decomposed by the projections E_a f(g) = |H|^{−1}Σ_h θ(h)^{−a} f(hg) (Λ_1° by the condition Σ_z f_l(τ^z) = 0); Theorem 1 with dim H¹(G, N_K) computed independently as the dimension of the H-invariants of H¹(P, N_K) = ker(Norm)/(τ − 1)N_K (valid as p ∤ [G : P]); Theorem 3(a), (c). Nets: the [CE] nets of orders 20 and 28 (d = 2); the family over Z_7 ⋊ F_3 and Z_13 ⋊ F_3 with random k_i (d = 3); random difference matrices over D_12 (p = 3, C = Z_2), Z_7 ⋊ Z_3, Z_3 × Z_2², Z_5 × Z_2², the dihedral group of order 20, Z_7 ⋊ Z_3² (C = Z_3); the order-63 net (441 pairs). **No mismatch** in 811 pairs (K, i) and 270 sets K. Values of c seen: 0, 1, 2, 3; of H¹: 0 to 3.
- `thm4_points.py` → `thm4_points.out`: the exact bound of Theorem 4′ for explicit points (table in §4).

Limits of these checks: in all computed nets w′ = 0 (no relation outside e_C N_K occurred), so the N_K′-part of Theorem 2 is tested only by the proof; the random difference matrices have few relations; d = 4, 5 were not checked on incidence matrices (the smallest orders are 3328 and 775).

### 8.2 First pass (programs of the first derivation; not rerun in the second pass)

`fam.py` (library), `check_h1.py`, `check_formula.py` (Theorem 2 on 23 nets of orders 20–80, d = 1, …, 5), `check_order63.py`, `check_excess.py` (increments of the family from the spaces Λ_a for d = 2, 3, 4, 5; for d = 3, r = 10, 11 over F_27 the increment is larger than the general-position bound), `search_d.py`, `search_t.py` (other k_i; failures at stages 7–10 for d = 3 and stage 11 for d = 5, never without ∞, largest excess 2), `hm_structure.py`. The first pass reported, from `search_d.py`, failures of 10-nets of order 117 (d = 3, nine rows); these come from choices of k_i outside Theorem 4 and were not rechecked.

## 9. Corrections

Second pass:

1. The claim that Theorem 4 attains the bound of Theorem 3 ("excess exactly d − 1", "least number of rows") is conditional on the rows-only stage (K, 0), which is not proved; Theorem 4 itself gives "at least d − 1". Stated so in §0 and Remark (iii).
2. "Fails by 3 at order 3328": the existence argument of Theorem 4 needs p ≥ d² − d + 2 = 14, and p = 13 there. The claim is now proved by Theorem 4′ with explicit points (§4). The case d = 5 (order 775, excess ≥ 4), left unchecked in the first pass, is proved in the same way.
3. Theorem 4′ (any number of rows, exact g_k for given points) replaces the unproved general-position statement of Remark (ii) for the instances used.
4. The list of new phenomena is restricted to odd p: for p = 2 an excess 5 (6-net of order 14, [CE, §7.1]) and an even number of classes (Howard–Myrvold, k = 4) were already known. (The remark in VS §7, "an excess larger than 1 in any net with p ∥ n; none is known to us", is not affected: VS assumes p odd throughout. This sentence was corrected in the third pass.)
5. The consequence for the d = 2 family is stated as conditional on VS2(3) (derived once).
6. Corollary C: the "if" direction uses Corollary CN1.1 (normal p-complement), not Theorem 3, which needs a normal Sylow p-subgroup.
7. Definitions made explicit: W_1° comes from tuples with all components of degree ≤ p − 2; the stage for ∞ in Theorem 2(4); Theorem 1 needs r ≥ 2 for the second statement.

No error was found in the proofs of Theorems 1, 2, 3, 4 and Proposition B.

Third pass (all proofs derived again without copying; no error found in any proof; the following statements around them were corrected):

8. §2: for p ∤ n the text said that the centre class "costs exactly 1 at every row". With the definition of c_K(i) it costs 0 (H¹ = 0); it is the increment of ∞ that is 1.
9. §0: "for p = 2 none of these three phenomena is new in kind" was too strong for the third one (odd order), which cannot occur for p = 2 at all; and VS §7 is about odd p, so it was not "wrong for p = 2" (item 4).
10. §0: the slogan "H-invariant relations do not count, θ-semi-invariant ones count twice" holds for d ≥ 2 only (for d = 1 the H-invariant ones of degree ≤ p − 2 count once); and Theorem 3 for d = 1 is the case G = Z_p × H of Theorem CN1, not CN1 itself.
11. Remark (ii) of §4 stated the general-position value of g_k without proof. It now gives the exact identity g_k = ρ_k − ρ_{k−1} for any points, with its proof, and the bound 2ρ_{d−1} − ρ_{d−2} of Theorem 4′.
12. §7: the case r = |R| of the counting argument forces R to be a field; said so.

## 10. Literature

The literature on the original conjecture was searched for the README of [CE] (Moorhouse's papers 1991–2010 and slides, the theses of Dougherty, Howard, Delisle and Peeters as far as accessible, Bright–Keita–Stevens 2025, Gill–Wanless 2022, the works citing [M91a] in OpenAlex). For this note a further short web search (arXiv and general) for counterexamples of odd order, with an even number of classes, or with an excess larger than 1 for an odd prime, found nothing beyond the counterexamples of order 10 with p = 2 and k = 4 (Howard–Myrvold; Delisle). Moorhouse's page on the Howard–Myrvold net calls it the first known counterexample and says that none is known for prime order. This is a statement about what we found, not a claim that the results are new. Not accessible to us: the journal versions of Howard–Myrvold (2010) and Peeters (1995).

- [M91a] G. E. Moorhouse, Bruck nets, codes, and characters of loops, Des. Codes Cryptogr. 1 (1991) 7–29; https://ericmoorhouse.org/pub/loop1.pdf.
- [HM-page] G. E. Moorhouse, The Howard–Myrvold 4-net of order 10; https://ericmoorhouse.org/pub/howard_myrvold.html.
