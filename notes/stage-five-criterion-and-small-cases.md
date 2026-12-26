# Stage 5 of Moorhouse's inequality for difference-matrix nets: an if-and-only-if, the prime 3, and the smallest failures

**Status.** Not peer reviewed, not formalised. Proofs by hand, below. Derivations and programs were made by AI (Claude, Anthropic). This is the second version: every statement of the first version was derived again line by line, independently, and the order-20 and order-12 statements were recomputed with programs written from the definitions only (§7). The corrections made in the second pass are listed in §9. No search of the literature was made for this note; nothing is claimed to be new.

This note continues `centre-class-formula-and-excess.md` (cited as [N1]; Theorems 1–4 there) and uses its notation: G = P ⋊ H, P = ⟨τ⟩ of order p odd, p ∤ |H|, h^{−1}τh = τ^{θ(h)}, θ : H → F^* of order d, F = F_p; rows u_l = h_l τ^{b_l} : X → G (|X| = n = |G|); θ_l = θ(h_l); K a set of r rows, ∞ the centre class, i ∈ K, T = K ∖ {i}; Λ_a(K), Λ_1°(K), W_a = π_i(Λ_a(K)), W_1° = π_i(Λ_1°(K)), w′, w = dim W_0, c = c_K(i) as in [N1, §3]; inc_T(i) = d(K) − d(T), inc_{T∪∞}(i) = d(K ∪ ∞) − d(T ∪ ∞). [CE] is the README of *moorhouse-rank-conjecture-counterexamples-odd-primes*; VS, CN, CT are the notes `stages-of-the-dihedral-family-and-the-top-stage.md`, `normal-p-complements-and-the-centre-class.md` and `nets-with-central-translations-order-4p.md` (with `sign-rows-and-five-rows.md`, Lemma CT8.1), and [DM] is `difference-matrix-nets.md`. For d = 2 we write ε = θ, ε_l = ε(h_l) ∈ {±1} and β_l = ε_l b_l; then θ_l z + b_l = ε_l(z + β_l).

We use two facts throughout.

- (I) *Independence of sign rows* [CE, §2(D)]: for a non-trivial homomorphism ψ : G → {±1} and at most four rows, the rows ψ(u_l) are linearly independent over F. (The proof uses only that ψ(u_l^{−1}u_i) is balanced for l ≠ i; note that pairwise orthogonality over ℤ alone would not give independence over F.) For d = 2 we apply it to ψ = ε ∘ (G → G/P ≅ H), so ψ(u_l) = ε_l.
- (II) *Degree parity for d = 2 and r ≤ 4.* If (φ_l) ∈ Λ_a(K) is non-zero with largest degree D and leading vector c, then Σ_l ε_l^{a+D} c_l = 0 on X; by (I) this forces c = 0 unless a + D is even, and then Σ c_l = 0. So non-zero elements of Λ_1(K) have odd largest degree, those of Λ_0(K) even largest degree, and Λ_1(K) contains no non-zero constant tuple.

## 0. Results

| | statement |
|---|---|
| Lemma S | d = 2, at most four rows: no relation (c_l z + c′_l) ∈ Λ_1(K) has a leading vector c with exactly two non-zero coordinates. In particular, for p = 3 the space U of leading vectors of such relations has dimension ≤ 1. |
| Theorem 5 | **Stage 5, if and only if.** d = 2, K four rows, i ∈ K, and the 4-net K satisfies its stage for i. Then stage 5 fails for (K ∪ ∞, i) ⇔ β_l = f + λ_l g + Σ_m a_{lm} ε_m (l ∈ K) with functions f, g on X, pairwise distinct λ_l ∈ F and constants a_{lm}, and t_i := Σ_l c^{(i)}_l a_{li} ≠ 0. Then p ≥ 5 and the excess is exactly 1. For d ≠ 2 it never fails. Stage 5 for ∞ always holds (d = 2). |
| Theorem 6 | **p = 3.** Over every group Z_3 ⋊ H (3 ∤ \|H\|), a 5-net K ∪ ∞ with four rows satisfies stage 5 for a row whenever the 4-net K does, and always for ∞. |
| Theorem 7 | In the family of [N1, §4] (any ring R, any d ≥ 2): no set of rows without ∞ violates a stage; so the excess is ≤ d − 1 always, and the excess d − 1 of [N1, Theorem 4] is exact. A failure needs r ≥ 4 rows if d = 2 and r ≥ d + 3 rows if d ≥ 3. So in the family **stage 6 never fails for d ≥ 3**, and for d = 3 the least number of rows of a failure is exactly 6. |
| Proposition 8 | Any difference matrix, d ≥ 5, five rows: stage 6 holds for (K ∪ ∞, i) if the sets of rows K′ ⊆ K satisfy their stages and the rows θ^a(u_l) are independent for a ≢ 0. For d = 3 and d = 4 the general case is open. |
| §5 | Rows without ∞: no reduction to the conjecture for prime order was found; what the question reduces to is stated. |
| §6 | Smallest failures **of the centre-class kind** (a stage (K ∪ ∞, i), i a row, fails while (K, i) holds), over groups with a normal Sylow p-subgroup of order p, p odd: order 20 (k = 5, p = 5); no smaller order, no fewer classes, and for stage 5 no smaller prime. 63 is the smallest odd order in the family. Failures of other kinds (rows only) are not excluded at all orders below 20; see §6 for what is and is not known. |

## 1. Two rows cannot carry a linear relation

**Lemma S.** Let d = 2 and let K have r ≤ 4 rows. If (c_l z + c′_l)_{l∈K} ∈ Λ_1(K), then c does not have exactly two non-zero coordinates.

*Proof.* By definition (c_l z + c′_l) ∈ Λ_1(K) means Σ_l ε_l(c_l ε_l(z + β_l) + c′_l) = 0, i.e. Σ c_l = 0 and

Σ_l c_l β_l + Σ_l c′_l ε_l = 0 on X.  (1.1)

Suppose c = γ(e_i − e_l), γ ≠ 0, l ≠ i. Then β_i − β_l = Σ_m e_m ε_m with e_m = −c′_m/γ (m ∈ K), and multiplying by ε_i,

ε_i(β_i − β_l) = e_i + Σ_{m∈K∖i} e_m σ_m,  σ_m = ε_i ε_m.

From τ h = h τ^{θ(h)} one gets u_l^{−1}u_i = τ^{−b_l} h_l^{−1}h_i τ^{b_i} = h_l^{−1}h_i τ^{b_i − ε_lε_i b_l} = h_l^{−1}h_i τ^{ε_i(β_i − β_l)}. As x ↦ u_l^{−1}u_i is a bijection X → G, for each h ∈ H there are exactly p points x with h_l^{−1}h_i = h, and on them the exponent takes every value of F once. So ε_i(β_i − β_l) takes every value of F exactly n/p times, and Σ_x ζ^{ε_i(β_i − β_l)} = 0 for ζ = e^{2π√−1/p}.

There are at most three functions σ_m. Each σ_m = ε(h_m^{−1}h_i) and each product σ_mσ_{m′} = ε_mε_{m′} = ε(h_{m′}^{−1}h_m) (m ≠ m′) is ε of the H-part of a quotient of two rows, hence takes each sign n/2 times. By Fourier inversion on {±1}^3, the number of x with prescribed signs (σ_m(x)) = (s_m) is (n/8)(1 + κ Π_m s_m) with κ = n^{−1}Σ_x Π_m σ_m(x) (for fewer than three functions the analogous count has no κ-term). Write ζ^{e s} = C_m + s S_m for s = ±1, with C_m = cos(2πe_m/p) and S_m = √−1 sin(2πe_m/p). Summing over the sign patterns,

Σ_x ζ^{ε_i(β_i − β_l)} = ζ^{e_i} n (Π_m C_m + κ Π_m S_m)

(the term with κ is absent for fewer than three functions). Each C_m is real and non-zero, because cos(2πe/p) = 0 would need 4e ≡ p (mod 2p), impossible for odd p. Π_m S_m is a product of three purely imaginary numbers, so purely imaginary, and κ is real. So Π C_m + κ Π S_m has non-zero real part, and the sum is not 0, a contradiction. ∎

*Remarks.* (i) Nothing is assumed about H or about p beyond p odd. (ii) For five rows there are four functions σ_m, Π S_m is real, and the argument fails. (iii) For p = 3: the space U ⊂ S = {c ∈ F^K : Σ c_l = 0} of leading vectors of relations (c_l z + c′_l) ∈ Λ_1(K) contains no vector of weight 2; every 2-dimensional subspace of S ⊂ F_3^4 has the form S ∩ v^⊥ and contains e_l − e_m whenever v_l = v_m, which happens for some l ≠ m since F_3 has three elements. So dim U ≤ 1 for p = 3 and four rows.

## 2. Stage 5

For four rows with pairwise distinct λ_l ∈ F and i ∈ K let c^{(i)} be the vector supported on K ∖ i with Σ c_l = Σ c_l λ_l = 0. It is unique up to a factor, and its three coordinates on K ∖ i are non-zero (c^{(i)} ∝ (λ_m − λ_{m′}, λ_{m′} − λ_l, λ_l − λ_m) on K ∖ i = {l, m, m′}).

**Theorem 5.** Let d = 2, K a set of four rows, i ∈ K, and suppose the 4-net K satisfies its stage for i (inc_T(i) ≤ 3). Then the following are equivalent.

(a) Stage 5 fails for (K ∪ ∞, i): rank_p(K ∪ ∞) − rank_p(T ∪ ∞) < n − 4, i.e. inc_{T∪∞}(i) ≥ 5.
(b) There are functions f, g : X → F, pairwise distinct λ_l ∈ F and constants a_{lm} ∈ F (l, m ∈ K) with

β_l = f + λ_l g + Σ_m a_{lm} ε_m for all l ∈ K, and t_i := Σ_l c^{(i)}_l a_{li} ≠ 0.

In this case p ≥ 5, inc_{T∪∞}(i) = 5 (excess exactly 1), w′ = 0 and W_1 = W_1° = P_1 (the polynomials of degree ≤ 1). The implication (b) ⇒ (a) holds without the hypothesis on the 4-net. For d = 1 and for d ≥ 3, (a) never holds under the hypothesis ([N1, Theorem 3(c)]: an excess 1 needs r ≥ 5 rows if d ≥ 3, and is impossible if d = 1). Stage 5 for the class ∞ always holds for four rows (d = 2).

*The number t_i is well defined.* For fixed f, g the a_{lm} are unique by (I). The data (f, g, a) can be changed to (f + Σ_m x_m ε_m, g + Σ_m y_m ε_m, a_{lm} − x_m − λ_l y_m), and t_i changes by −Σ_l c^{(i)}_l (x_i + λ_l y_i) = 0. Replacing λ by αλ + β (α ≠ 0) with g ↦ g/α, f ↦ f − βg/α multiplies c^{(i)} and t_i by a common non-zero factor. (Also, by (I) and Lemma S, the λ in (b) are determined up to such an affine change: see the proof of (a) ⇒ (b).)

*Proof.* (b) ⇒ (a). For c ∈ F^K with Σ c_l = Σ c_l λ_l = 0 we get Σ_l c_l β_l = Σ_m (Σ_l c_l a_{lm}) ε_m, so (1.1) holds with c′_m = −Σ_l c_l a_{lm}, and (c_l z + c′_l) ∈ Λ_1(K). All components have degree ≤ 1 ≤ p − 2, so these tuples lie in Λ_1°(K). For c = c^{(i)} the i-component is the constant −t_i ≠ 0. The space of such c is 2-dimensional and its intersection with {c_i = 0} is spanned by c^{(i)}, so it contains a c with c_i ≠ 0, whose i-component has degree 1. Hence W_1° ⊇ P_1, so dim W_1 ≥ dim W_1° ≥ 2, and [N1, Theorem 2(3)] gives inc_{T∪∞}(i) = w′ + 1 + dim W_1° + dim W_1 ≥ 5 > 4.

(a) ⇒ (b). By [N1, Theorem 3(c)] (the stage (K, i) holds) the excess e satisfies 1 ≤ e ≤ c − 1 ≤ d − 1 = 1, so e = 1, c = 2, and by [N1, Theorem 3(a)] dim W_1° = w + 1. Then

3 ≥ inc_T(i) = w′ + w + dim W_1 ≥ w′ + w + dim W_1° = w′ + 2w + 1,

and w ≥ 1 give w = 1, w′ = 0 and dim W_1 = dim W_1° = 2. So W_0 is the constants, and ∂W_1 ⊂ W_0 ([N1, Theorem 2(1)]: ∂Λ_1 ⊂ Λ_2 = Λ_0) gives W_1 ⊂ P_1 (a polynomial of degree D with 2 ≤ D ≤ p − 1 has a non-constant derivative), hence W_1 = W_1° = P_1. Also inc_{T∪∞}(i) = 1 + 2 + 2 = 5.

*Every element of Λ_1(K) has degree ≤ 1.* Let Φ ∈ Λ_1(K) have largest degree D; D is odd by (II). Suppose D ≥ 3. Then ∂Φ ∈ Λ_0(K) has largest degree D − 1 ≥ 2, so Λ_0(K) contains the 3-dimensional space of constant relations (Σ c_l = 0) and ∂Φ, and dim Λ_0(K) ≥ 4. Since π_i(Λ_0(K)) = W_0 has dimension 1 and its kernel is Λ_0(T), dim Λ_0(T) ≥ 3. Further, π_i(Φ) ∈ W_1 = P_1, so ∂²Φ has i-component 0 and lies in Λ_1(T); it is non-zero, of largest degree D − 2 ≥ 1 (the leading coefficient is multiplied by D(D − 1) ≠ 0 in F, as D ≤ p − 1). By [N1, Theorem 2(1)], d(T) ≥ dim Λ_0(T) + dim Λ_1(T) ≥ 4. But T is a 3-net of order n with p ∥ n, so d(T) ≤ 3 [M91a, Theorem 4.2]. Hence D ≤ 1.

*The leading vectors.* Let S = {c ∈ F^K : Σ c_l = 0} and E the span of the ε_m, m ∈ K. By (1.1) and (I), the elements of Λ_1(K) of degree ≤ 1 are exactly the tuples (c_l z + c′_l) with c ∈ U := {c ∈ S : Σ c_l β_l ∈ E} and c′ determined by c; the map to c is injective, because Λ_1(K) contains no non-zero constant tuple (II). Choose F₁, F₂ ∈ Λ_1(K) with i-components 1 and z (possible as W_1 = P_1); they have degree ≤ 1. The leading vector of F₁ is non-zero (F₁ is not constant) with i-coordinate 0, and that of F₂ has i-coordinate 1. So dim U ≥ 2. By Lemma S, U contains no vector of weight 2, in particular no e_l − e_m; hence U ≠ S, dim U = 2 and U = S ∩ v^⊥ for some v ∈ F^K not proportional to (1, 1, 1, 1). Since e_l − e_m ∈ U iff v_l = v_m, the four coordinates v_l are pairwise distinct; so p ≥ 5. Put λ = v.

The linear map c ↦ (Σ_l c_l β_l mod E) from S to F^X/E has kernel U, and S/U is 1-dimensional and detected by c ↦ Σ λ_l c_l; so there is g : X → F with Σ_l c_l β_l ≡ (Σ_l λ_l c_l) g (mod E) for all c ∈ S (take g = Σ_l c⁰_l β_l for some c⁰ ∈ S with Σ λ_l c⁰_l = 1). Then Σ_l c_l (β_l − λ_l g) ∈ E for all c ∈ S; with c = e_l − e_m this says that β_l − λ_l g ≡ f (mod E) for a function f independent of l. This is the shape in (b).

Finally the leading vector of F₁ lies in U ∩ {c_i = 0} = {c : c_i = 0, Σ c_l = Σ λ_l c_l = 0}, so it is α c^{(i)} with α ≠ 0. Substituting the shape of (b) into (1.1) and using (I) gives c′_m = −Σ_l c_l a_{lm}; so the i-component of F₁ is −α t_i = 1, and t_i ≠ 0.

*The class ∞.* By [N1, Theorem 2(2)], d(K ∪ ∞) − d(K) = 4 + dim Λ_1°(K) − dim Λ_0(K). The map ∂ : Λ_1°(K) → Λ_0(K) is injective, since its kernel consists of constant tuples in Λ_1(K), which vanish by (II). So the increment is ≤ 4. ∎

So every failure of stage 5 of this kind, over any group Z_p ⋊ H with an action of order 2 and any order n = p|H|, has the shape found in [CE, §6]: the exponents are affine in one function g with four distinct slopes, up to a combination of the four sign rows, and the failure is caused by the coefficient of the omitted row's own sign. [CE, Theorem 4(3), (4)] is the case of the family, where f = 0, g = ω and the a_{lm} are the coefficients of k_l in the basis ε_m.

**Theorem 6 (p = 3).** Let G = Z_3 ⋊ H with 3 ∤ |H| (any action), and K four rows of a difference matrix over G. If the 4-net K satisfies its stage for the row i, then K ∪ ∞ satisfies stage 5 for i. Stage 5 for ∞ always holds.

*Proof.* d divides p − 1 = 2. If d = 1, [N1, Theorem 3(c)] gives e ≤ c − 1 ≤ 0 (this is also Theorem CN1), and for ∞, Λ_1 = Λ_0, so dim Λ_1° ≤ dim Λ_0 and [N1, Theorem 2(4)] applies (also Theorem CT1). If d = 2, (a) of Theorem 5 would force four distinct elements of F_3. Stage 5 for ∞ is the last part of Theorem 5. ∎

The step that needs p ≥ 5 is Remark (iii) after Lemma S: for p = 3 the space U has dimension ≤ 1, while a failure needs dim U ≥ 2.

What stays open for p = 3: nets K ∪ ∞ with five or more rows (Lemma S is not available: four sign functions σ_m admit a real term Π S_m), the stages of sets of rows, and groups whose Sylow 3-subgroup is not normal and which have no normal 3-complement (S_4, …). We know no difference matrix with five rows over a group Z_3 ⋊ H with a non-trivial action.

## 3. The family: rows only, and the least number of rows

The family of [N1, §4]: R a finite commutative ring, E = (R, +), θ : E → F^* a character of order d ≥ 2, p ∤ |R|, G = Z_p ⋊ E, μ_1, …, μ_r ∈ R with all differences units, λ_1, …, λ_r ∈ F pairwise distinct (r ≤ p), k_i : R → F, X = R × F and u_i(j, ω) = (μ_i j) τ^{θ_i(j)(λ_i ω + k_i(j))}, θ_i(j) = θ(μ_i j). Write s_i = z + λ_i ω + k_i(j); a relation in the χ-part has the form f_i(eτ^z) = χ(e)φ_i(z), and the condition is Σ_i χ(μ_i j) φ_i(θ_i(j) s_i) = 0 for all j, z, ω, a polynomial identity in (z, ω) for fixed j (all degrees ≤ p − 1).

*Basic facts.* For a character ψ ≠ 1 of E (values in F̄), the functions j ↦ ψ(μ_i j), i = 1, …, r, are distinct characters of E (ψ((μ_i − μ_l)·) ≠ 1 because μ_i − μ_l is a unit), hence independent over F̄. Comparing the coefficients of z^D in the identity for an element of the χ-part of N_K ⊗ F̄ with largest degree D and leading vector c gives Σ_i (χθ^D)(μ_i j) c_i = 0 for all j. So c = 0 unless χ = θ^{−D}. Consequently: N_K′ = 0 and w′ = 0; a non-zero element of Λ_a(K) has largest degree k ≡ −a (mod d); its leading vector satisfies Σ c_i = 0; and the part of total degree k of the identity, Σ_i c_i (z + λ_i ω)^k = 0, gives c ∈ Vand_k(K) = {c : Σ c_i λ_i^e = 0, 0 ≤ e ≤ k} (binomial coefficients C(k, e) ≠ 0 as k < p). Let U_k(K) ⊂ Vand_k(K) be the space of leading vectors of the elements of Λ_{−k}(K) with all degrees ≤ k, and u_k = dim U_k. Then all degrees are ≤ r − 2 and d(K) = Σ_k u_k(K). Families k, k′ are *equivalent on K* if k′_i = k_i + f + λ_i g + a_i θ_i^{−1} with f, g : R → F and a_i ∈ F; *trivial* means equivalent to 0. Equivalent families have the same dimensions of all Λ_a(K′), Λ_1°(K′), W_a, W_1° for all K′ ⊆ K (substitute z ↦ z + f(j), ω ↦ ω + g(j), and φ_i(t) ↦ φ_i(t − a_i), which is degree-preserving and acts on each component by a translation).

**Theorem 7.** In the family, for K with r rows, i ∈ K, T = K ∖ {i}:

1. u_k(K) ≤ u_{k−1}(T) for k ≥ 1, and inc_T(i) = d(K) − d(T) ≤ r − 1. **No set of rows without ∞ violates a stage.**
2. So [N1, Theorem 3(c)] applies without a hypothesis: the excess of (K ∪ ∞, i) is at most d − 1, and an excess e ≥ 1 needs r ≥ 2 + (e+1)(e+2)/2 rows if e ≤ d − 2 and r ≥ 1 + d(d+1)/2 if e = d − 1. The bound d − 1 is attained, and exactly, by [N1, Theorem 4]. Stage r + 1 for ∞ always holds.
3. If U_k(K) = Vand_k(K) for some 2 ≤ k ≤ r − 2, the k_i are trivial on K; and for trivial k_i every stage of every subnet of K ∪ ∞ holds.
4. If a stage (K ∪ ∞, i), i a row, fails, then r ≥ 4 for d = 2 and r ≥ d + 3 for d ≥ 3.

*Proof.* (1) Let (φ_l) ∈ Λ_a(K). The identity Σ_l θ_l^a φ_l(θ_l s_l) = 0 holds as a polynomial identity in z and ω. Apply ∂_ω − λ_i ∂_z: since ∂_ω φ_l(θ_l s_l) = λ_l θ_l φ_l′(θ_l s_l) and ∂_z φ_l(θ_l s_l) = θ_l φ_l′(θ_l s_l), we get Σ_{l≠i} θ_l^{a+1}(λ_l − λ_i) φ_l′(θ_l s_l) = 0, i.e. ((λ_l − λ_i)φ_l′)_{l∈T} ∈ Λ_{a+1}(T). If (φ_l) has largest degree k ≥ 1 and leading vector c, the image has degree ≤ k − 1 and coefficient vector (k(λ_l − λ_i)c_l)_{l∈T} of t^{k−1}. The linear map c ↦ (k(λ_l − λ_i)c_l)_{l≠i} sends U_k(K) into U_{k−1}(T) and is injective (k ≠ 0 in F, and a vector of U_k(K) supported on {i} is 0 because Σ c_l = 0). So u_k(K) ≤ u_{k−1}(T), and

d(K) − d(T) = u_0(K) + Σ_{k≥1}(u_k(K) − u_{k−1}(T)) ≤ u_0(K) = r − 1.

(2) The first part is [N1, Theorem 3(c)] with (1). For exactness: [N1, Theorem 4] gives an excess ≥ d − 1, and (2) gives ≤ d − 1. For ∞: a non-zero element of Λ_1(K) has largest degree D ≡ −1 (mod d), so D ≥ d − 1, and D ≤ r − 2 < p; so ∂^{d−1} maps Λ_1(K) injectively into Λ_d(K) = Λ_0(K) (the leading coefficient is multiplied by D(D−1)⋯(D−d+2) ≠ 0). Hence dim Λ_1°(K) ≤ dim Λ_1(K) ≤ dim Λ_0(K), and [N1, Theorem 2(4)] applies.

(3) *First part.* Let k be as stated and e = r − 1 − k ≥ 1. Write an element of Λ_{−k}(K) of largest degree k as φ_i = c_i t^k + c′_i t^{k−1} + …. As θ_i^{−k+k} = 1, θ_i^{−k}φ_i(θ_i s_i) = c_i s_i^k + θ_i^{−1}c′_i s_i^{k−1} + (lower). With L_i = z + λ_i ω, the part of total degree k − 1 in (z, ω) is Σ_i (k c_i k_i(j) + θ_i(j)^{−1}c′_i) L_i^{k−1} = 0, so

(k c_i k_i(j) + θ_i(j)^{−1} c′_i)_i ∈ Vand_{k−1}(K) for every j.  (3.1)

Two elements with the same leading vector differ by an element of Λ_{−k}(K) of largest degree < k, hence ≤ k − d ≤ k − 2 (here d ≥ 2 is used), which does not change c′. So c′ is a linear function of c ∈ U_k(K) = Vand_k(K). By Lagrange interpolation, Vand_s(K) = {(w_i P(λ_i))_i : deg P ≤ r − 2 − s} with w_i = Π_{l≠i}(λ_i − λ_l)^{−1}. Write c_i = w_i P(λ_i) (deg P ≤ e − 1) and c′_i = k w_i γ_i(P), γ_i linear in P. Dividing (3.1) by k w_i: for every P of degree ≤ e − 1 and every j there is Q_{j,P} of degree ≤ e with

P(λ_i) k_i(j) + θ_i(j)^{−1} γ_i(P) = Q_{j,P}(λ_i) for all i ∈ K.  (3.2)

Replace k_i by k_i + γ_i(1)θ_i^{−1} (an equivalent family; it still satisfies U_k = Vand_k, and (3.2) holds for it with the new γ_i(P) = γ_i(P) − γ_i(1)P(λ_i), which vanish for P = 1, because φ_i(t) ↦ φ_i(t − a_i) changes c′_i to c′_i − k a_i c_i). Then (3.2) for P = 1 says k_i(j) = Q_j(λ_i) with deg Q_j ≤ e. Suppose deg Q_j ≤ s for all j, with 2 ≤ s ≤ e. Take P = λ^{e+1−s} (degree between 1 and e − 1). By (3.2), θ_i(j)^{−1}γ_i = H_j(λ_i) for all i, where H_j = Q_{j,P} − λ^{e+1−s}Q_j has degree ≤ e + 1 and its coefficient of λ^{e+1} is minus the coefficient of λ^s in Q_j. Let Σ = {i : γ_i ≠ 0}. All H_j lie in the space of polynomials of degree ≤ e + 1 vanishing at the λ_i, i ∉ Σ, of dimension max(e + 2 − (r − |Σ|), 0) = max(|Σ| + 1 − k, 0). The vectors (H_j(λ_i))_{i∈Σ} = (θ_i(j)^{−1}γ_i)_{i∈Σ}, j ∈ R, span F^Σ, because the functions θ_i^{−1} = θ^{−1}(μ_i ·) are distinct characters of E and hence independent. So |Σ| ≤ max(|Σ| + 1 − k, 0), which for k ≥ 2 forces Σ = ∅. Then each H_j has r > e + 1 zeros, so H_j = 0, and the coefficient of λ^s in Q_j vanishes: deg Q_j ≤ s − 1. After finitely many steps deg Q_j ≤ 1, i.e. k_i(j) = f(j) + λ_i g(j), and k is trivial. (This is the proof of VS2(1), with ε_i replaced by θ_i^{−1}; we have re-derived it here in full.)

*Second part.* Take k_i = 0. For K′ ⊆ K and c ∈ Vand_k(K′) the tuple (c_l t^k) lies in Λ_{−k}(K′) (θ_l^{−k}c_lθ_l^k L_l^k summed is 0). So U_k(K′) = Vand_k(K′), and these monomial tuples span Λ_{−k}(K′) together with the lower ones; hence W_a = π_i(Λ_a(K′)) is spanned by the monomials T^k with k ≡ −a (mod d) and Vand_k(K′) ∋ c with c_i ≠ 0, i.e. k ≤ r′ − 2 (r′ = |K′|). All degrees are ≤ r′ − 2 ≤ p − 2, so W_1° = W_1, and by [N1, Theorem 2(3)] (w′ = 0)

inc_{T′∪∞}(i) = 1 + #{0 ≤ k ≤ r′ − 2 : k ≡ −1 (mod d)} + #{1 ≤ k ≤ r′ − 2 : k ≢ 0 (mod d)}.

Let A = #{0 ≤ k ≤ r′ − 2 : k ≡ −1} and B = #{1 ≤ k ≤ r′ − 2 : k ≡ 0}. Every k ≡ −1 except possibly the largest is followed by k + 1 ≡ 0 with k + 1 ≤ r′ − 2, so A ≤ B + 1, and the increment is 1 + A + (r′ − 2 − B) ≤ r′. Rows-only stages hold by (1), stages for ∞ by (2).

(4) A failure needs c ≥ 2 ([N1, Theorem 3(c)], using (1)), so dim W_1° ≥ w + 1 ≥ 2, so dim Λ_1(K) = Σ_{k≡−1 (d)} u_k(K) ≥ 2. For d = 2: the odd k ≤ r − 2 exist only for r ≥ 3, and for r = 3 only k = 1 with u_1 ≤ dim Vand_1 = 1; so r ≥ 4. For d ≥ 3 the possible degrees are d − 1, 2d − 1, …. If 2d − 1 ≤ r − 2, then r ≥ 2d + 1 ≥ d + 3. Otherwise u_{d−1}(K) ≥ 2 (so d − 1 ≤ r − 2). The k_i are not trivial on K (else every stage holds, by (3)), and 2 ≤ d − 1 ≤ r − 2, so by (3) U_{d−1}(K) ≠ Vand_{d−1}(K) and u_{d−1}(K) ≤ dim Vand_{d−1}(K) − 1 = r − d − 1. Hence r ≥ d + 3. ∎

**Table for the family** (r rows and ∞, a row omitted; "≥ e" means that an example with excess e was computed in the first derivation, [N1, §8] and §7.2 here).

| d | no failure (proved) | least r with a failure | largest excess, by r |
|---|---|---|---|
| 2 | r ≤ 3; every odd r | 4 (stage 5) | 1 for r = 4, 6, 8 ([CE]); never more than 1 |
| 3 | r ≤ 5 | **6** (stage 7, order 63, incidence matrix [N1, §5]) | r = 6: 1; r = 7: 2 (= d − 1, the maximum); r = 8: ≥ 1; r = 9: ≥ 1 |
| 4 | r ≤ 6 | 7 or 8 (r = 8, stage 9, order 832 computed; nothing found for r = 7) | r = 8: ≥ 1; 9: ≥ 1; 10: ≥ 2; 11: 3 (maximum); 12: ≥ 2 |
| 5 | r ≤ 7 | 8, 9 or 10 (r = 10, stage 11, order 275 computed) | r = 16: exactly 4 ([N1, Theorem 4′] with explicit points, and (2)) |
| d ≥ 3 | r ≤ d + 2 | at least d + 3; at most 1 + d(d+1)/2 ([N1, Theorem 4]) | d − 1 at r = 1 + d(d+1)/2, and never for smaller r |

For d = 2 the odd r are excluded by parity: inc_{T∪∞}(i) = 1 + 2 dim W_1 is odd (w′ = 0, W_1° = W_1), so an excess 1 would need the even value r + 1. For d = 3, r = 8 an excess 2 is not excluded by the theorems (it needs r ≥ 7). The general-position values of [N1, Remark (ii)] suggest a smaller upper bound for the least r than 1 + d(d+1)/2; that remark is not proved.

## 4. Stage 6 for arbitrary difference matrices

**Proposition 8.** Let d ≥ 5, K five rows of a difference matrix over G = Z_p ⋊ H, i ∈ K. Suppose that every set K′ ⊆ K of rows satisfies its stages and that for every a ≢ 0 (mod d) the rows θ^a(u_l), l ∈ K, are linearly independent over F. Then stage 6 holds for (K ∪ ∞, i).

*Proof.* Suppose not. As the stage (K, i) holds, [N1, Theorem 3(c)] gives c ≥ 2, and [N1, Theorem 3(b)] gives

4 ≥ inc_T(i) = w′ + w + Σ_{a=1}^{d−1} dim W_a ≥ w′ + w + Σ_{a=1}^{d−1} max(w + c − a, 0) ≥ w′ + 1 + (2 + 1).

So w′ = 0, w = 1, c = 2, dim W_1 = dim W_1° = 2, dim W_2 = 1 and W_a = 0 for 3 ≤ a ≤ d − 1. As d ≥ 4, ∂W_2 ⊂ W_3 = 0, so W_2 is the constants, and ∂W_1 ⊂ W_2 gives W_1 = P_1. A constant tuple in Λ_a(K) with a ≢ 0 is 0 by the independence hypothesis. Let F₁, F₂ ∈ Λ_1°(K) have the i-components 1 and z, with largest degrees D₁, D₂. ∂^{D}F of an element F of Λ_1(K) of largest degree D is a non-zero constant tuple in Λ_{1+D}(K), so D ≡ −1 (mod d) and D ≥ d − 1 ≥ 4. The tuples ∂F₁, …, ∂^{D₁−1}F₁ and ∂²F₂, …, ∂^{D₂−1}F₂ have i-component 0, so they lie in N_T; they are non-zero, non-constant, and each family has pairwise different largest degrees. The constant relations of T have dimension 3. We may assume that the leading vectors of F₁ and F₂ are not proportional when D₁ = D₂: otherwise replace F₂ by F₂ − αF₁, whose i-component z − α still has degree 1 and whose largest degree is smaller.

- If D₁ ≠ D₂, the larger one is ≥ 2d − 1 ≥ 9 (both are ≡ −1 and ≥ d − 1). Its own derivatives listed above give at least 2d − 3 ≥ 7 independent non-constant elements of N_T, so d(T) ≥ 7 + 3.
- If D₁ = D₂ = D, then ∂²F₁ and ∂²F₂ both have largest degree D − 2 ≥ 2 and independent leading vectors (∂² multiplies leading vectors by D(D − 1) ≠ 0). With ∂F₁, …, ∂^{D−1}F₁ this gives D independent non-constant elements of N_T, so d(T) ≥ D + 3 ≥ 7.

But the stages of the subsets of T give d(T) ≤ 0 + 1 + 2 + 3 = 6. ∎

For d = 3 and d = 4 the same count does not give a contradiction; there a failure of stage 6 needs a relation of K that is θ-semi-invariant with i-component the constant 1 (for d = 3: W_1 = ⟨1, φ⟩, W_2 = ⟨φ′⟩, deg φ ≤ 2, where 1 ∈ W_1 because ∂ : W_1 → W_2 has a kernel; for d = 4: W_1 = P_1, W_2 = P_0). In the family this is impossible (Theorem 7(4)). **In general it is open.** For d = 2 and five rows, stage 6 holds in the family (Theorem 7, parity; VS1(6) for [CE]); in general it is open.

## 5. Rows without the centre class

Question: does Moorhouse's conjecture for nets of prime order imply the stages of the sets of rows for all G = Z_p ⋊ H? **We found no such reduction, and we do not think the statement is of that kind.** What can be said:

1. inc_T(i) = w′ + Σ_a dim W_a. The part Σ_a dim W_a depends only on (θ_l, b_l), i.e. on the images ū_l of the rows in Ḡ = G/ker θ = Z_p ⋊ μ_d. These form a difference matrix with λ = |ker θ| over Ḡ (every element of Ḡ occurs λ times as a difference), which is not a net. For d = 1 it is an r × mp array over Z_p with balanced differences; the stage is the *degree bound* of CN §3, which CN states as proved for r ≤ 4 and all m, and for r = 5, m = 1 by [DM, Theorem C] (p ≥ 7); it is open for r = 5, m ≥ 2 and for r ≥ 6. The conjecture for prime order is its case m = 1 and does not formally give m > 1.
2. If the columns X split into sets X_1, …, X_λ on each of which the ū_l form a difference matrix with λ = 1 over Ḡ, then every relation of K that is invariant under ker θ restricts to a relation of each of these r-nets of order pd, and Σ_a dim W_a ≤ r − 1 follows from the stage for one of them. For d = 1 this is the conjecture for prime order (with a group Z_p of central translations). For d ≥ 2 it is a statement about nets of order pd over the Frobenius group Z_p ⋊ Z_d, which for even d have at most two rows (cyclic Sylow 2-subgroup, Hall–Paige) and for odd d are not covered by the conjecture for prime order.
3. The part w′ (relations not invariant under ker θ) is controlled by the independence of character rows only (Lemmas CN2, CN2′, CT8.1), i.e. for few rows or large p.
4. In the family the stages of the rows hold unconditionally (Theorem 7(1)); the proof uses the second variable ω, which a general difference matrix does not have.

So "the original conjecture holds for the nets of difference matrices over G with ∞" is, by [N1, Theorem 2] and Theorem 5, equivalent to an explicit condition **together with** the rows-only stages, and these are not reduced to prime order.

## 6. The smallest failures

Throughout, p is odd, p ∥ n, and G has a normal Sylow p-subgroup (so G = P ⋊ H as above). A *centre-class failure* is a pair (K ∪ ∞, i), i a row, that violates its stage while the rows-only stage (K, i) holds.

*Facts used.* (A) Stages 2 and 3 hold for every net with p ∥ n (d of a 3-net is ≤ 3 [M91a, Theorem 4.2]). (B) A non-trivial cyclic Sylow 2-subgroup allows at most two rows (Hall–Paige), so at most three classes. (C) A centre-class failure needs d ≥ 2 and r ≥ 4 rows, and r ≥ 5 if d ≥ 3 ([N1, Theorem 3(c)]). (D) For three rows the stage (K ∪ ∞, ∞) always holds: by [N1, Theorem 1] it says dim H¹(G, N_K) ≤ 2; N_K contains the 2-dimensional trivial module of constant relations with quotient of dimension ≤ 1, a character χ of G trivial on P; dim Hom(G, F) = 1 if d = 1 (then use Theorem CT1) and 0 if d ≥ 2, and dim H¹(G, χ) ≤ dim H¹(P, F) = 1; so dim H¹ ≤ 1 for d ≥ 2.

**Centre-class failures.** By (C), (B): if n is even, the Sylow 2-subgroup is non-cyclic, so 4 | n; if n is odd, d ≥ 3 is odd, G = Z_p ⋊ H is non-abelian, and r ≥ 5. For n < 20 this leaves n = 12 (G dihedral, p = 3; the dicyclic group is excluded by (B), and Z_6 × Z_2 has d = 1). There Theorem 6 excludes a failure with four rows, and there is no difference matrix with five rows over the dihedral group of order 12 (complete enumeration, Theorem CT4 and [CE, §6.3]: no three pairwise orthogonal orthomorphisms); the odd orders < 20 have abelian groups (orders 3, 5, 7, 11, 13, 15, 17, 19). **So 20 is the smallest order of a centre-class failure, 5 the smallest number of classes of one (four rows and ∞), and for stage 5 the smallest prime is 5**: the 5-net of [CE, Theorem 1]. For p = 3 there is no centre-class failure at stage 5 over Z_3 ⋊ H (Theorem 6).

**Other failures below order 20 (not settled here).** A failure that is not of the centre-class kind contains a rows-only failure (a set K of rows and a row i with inc_T(i) > r − 1), or is a failure (K ∪ ∞, ∞). At the orders n < 20 with p odd, p ∥ n:
- even n ≠ 12: at most three classes by (B), so no failure by (A);
- n = 12: no failure for any group of order 12 (Theorem CT4, complete enumeration; for D_12 recomputed in §7.1);
- odd n: G is cyclic (d = 1), so the stages with ∞ follow from the rows-only stages (Theorems CN1, CT1); the rows-only stages hold for at most four rows (degree bound, CN §3) and for five rows over Z_p, p ≥ 7 [DM, Theorem C] as quoted in CN. Not settled here: n = 5 and 7 with r ≥ 5 resp. r ≥ 6 rows (such nets lie in AG(2, n) by completion, but we did not check their stages), n = 11, 13, 17, 19 with r ≥ 6 rows (the conjecture for prime order for these nets), and n = 15 with r ≥ 5 rows.

So the statement "order 20 is the smallest order of a failure among all nets of difference matrices over groups with a normal Sylow p-subgroup" is **proved only for centre-class failures**; for rows-only failures it holds at the even orders and depends, at the odd orders below 20, on the cases just listed. Similarly, "5 is the smallest number of classes" is proved for centre-class failures; a rows-only failure of a 4-net over a group with d ≥ 2 is not excluded in general (only in the family, Theorem 7(1), and at n = 12).

*Odd order, in the family.* A centre-class failure needs d ≥ 3 odd and, in the family, r ≥ d + 3 ≥ 6 rows (Theorem 7(4)). So R has odd order, a set of six elements with unit differences (all residue fields of R have at least six elements) and a character of order d ≥ 3 of (R, +). The smallest such R is F_9 with d = 3 (R = F_7 forces d = 7 and r ≤ 7 < d + 3); p ≡ 1 (mod 3) and p ≥ r ≥ 6 give p = 7. **Order 63 is the smallest odd order of a failure in the family**, and k = 7 its smallest number of classes there (a failure with six rows and ∞ occurs at order 63, [N1, §5]). For d = 5 the smallest order of the family with eight rows is 25·11 = 275 (R = F_25, p = 11).

*Not decided.* The odd orders 21, 39, 57 (Z_p ⋊ Z_3) and 55 (Z_11 ⋊ Z_5): a centre-class failure would need a difference matrix with at least five rows over the non-abelian group of that order (Theorem 3(c)), with the relations described in §4 (for order 55 and five rows, Proposition 8 excludes it under its hypotheses). The family gives at most three rows at the orders 21, 39, 57 (R = F_3) and at most five at order 55 (R = F_5), fewer than the d + 3 rows a failure in the family needs. We do not know whether difference matrices with five rows over these groups exist.

*By prime.* p = 3: no centre-class failure at stage 5 over Z_3 ⋊ H (Theorem 6); stages ≥ 6, rows-only stages and other groups open; no example. p = 5: order 20. p = 7: orders 28 (d = 2) and 63 (d = 3).

## 7. Computations

### 7.1 Second pass (programs written from the definitions; one thread, a few minutes in all)

- `s5lib.py`: the groups Z_p ⋊ Z_2² (multiplication table checked for associativity and for h^{−1}τh = τ^{θ(h)}), difference matrices, incidence matrices with the net axioms, ranks and null spaces over F_p, and the criterion of Theorem 5 computed from the rows: the space U (by solving (1.1) for (c, c′)), the test for vectors of weight 2 in U, and t_i ≠ 0 (as c′_i ≠ 0 for the element of U with c_i = 0). This criterion is an equivalent form of (b) (proof of Theorem 5) and is computed without reference to how the matrix was built.
- `check_order20.py` → `check_order20.out`. Order 20, G = Z_5 ⋊ Z_2² (dihedral, d = 2), p = 5. Four sources of difference matrices with four rows: (1) 12 nets of the family of [CE, §6.1] with random λ and k; (2) 30 SAT instances (u_1 = 1, u_2 = id, u_3, u_4 free, encoded with permutation and pair variables) with condition (b) imposed column by column for random distinct λ and random a_{lm} (f, g and all H-parts free); (3) 10 SAT instances without extra conditions; (4) 30 SAT instances with one prescribed relation (c_l z + c′_l) of Λ_1(K) whose leading vector has weight 2, 3 or 4. For each matrix and each row the prediction of Theorem 5 is compared with the increment on the incidence matrix (100 × 400) over F_5; also Lemma S, the stage of the 4-net and the stage for ∞. Results: see the table below.
- `check_order12.py` → `check_order12.out`. Order 12, p = 3. All difference matrices with four rows over D_12 = Z_3 ⋊ Z_2², normalised (u_1 = 1, u_2 = id, u_3(1) = u_4(1) = 1, u_3, u_4 unordered): 6336 normalised orthomorphisms and 3456 matrices, as in [CE, §6.3]. For each: dimensions of all 31 sets of classes of the 5-net from the incidence matrix (60 × 144) over F_3, all stages, and the space U. For Z_3 × Z_2² (d = 1; 16512 orthomorphisms, 32256 matrices) a random sample of 3000.

*Order 20* (68 nets, 272 pairs (net, row); every 4-net stage held, so the hypothesis of Theorem 5 was always satisfied):

| source | nets | pairs with (b) and t_i ≠ 0 | of these, stage 5 fails (increment 5) | pairs without | of these, stage 5 holds | dim U |
|---|---|---|---|---|---|---|
| family [CE, §6.1] | 12 | 41 | 41 | 7 | 7 (increment 3) | 2 |
| SAT with (b) | 30 | 103 | 103 | 17 | 17 (increment 3) | 2 |
| SAT, one relation | 16 | 4 | 4 | 60 | 60 (increment 1 or 3) | 1 or 2 |
| SAT, no condition | 10 | 0 | – | 40 | 40 (increment 1) | 0 |

No mismatch: stage 5 failed exactly for the pairs predicted by Theorem 5, always with increment exactly 5. Lemma S: no space U contained a vector of weight 2, and all 10 SAT instances with a prescribed relation whose leading vector has weight 2 have no solution (weight 3: 10 of 10 solved; weight 4: 6 solved, 4 undecided in 10 seconds). The increment for ∞ was 1, 2 or 3 (allowed 4).

*Order 12* (p = 3). D_12, all 3456 matrices: d(K ∪ ∞) = 4 in every case (only the constant relations), every stage of every set of classes holds, dim U = 0 throughout (Lemma S allows ≤ 1). Z_3 × Z_2², 3000 of 32256 matrices: d(K ∪ ∞) = 7 in every case, every stage holds. So for four rows over the groups Z_3 ⋊ Z_2² nothing fails, in agreement with Theorem 6 and Theorem CT4.

Limits: order 20 tests only the dihedral group (H = Z_2²); the SAT-built matrices are not uniformly random; for order 12 the trivial action was sampled, not enumerated.

### 7.2 First pass (programs of the first derivation; not rerun in the second pass)

One thread; every run at most a few minutes. `p3_search.py` encodes "a difference matrix with four rows over Z_p ⋊ H with two given relations A, B of degree ≤ 1" as an exact-cover problem and solves it with a SAT solver; a solution is rebuilt as a net and its ranks are computed from the incidence matrix.

| program | what | result |
|---|---|---|
| `p3_search.py control` | p = 5, dihedral group of order 20, the parameters of [CE, Theorem 1] | a solution; increment 5 on the incidence matrix |
| `p5_lemma_test.py` | order 20, 141 random parameter sets (A, B) | span of the leading vectors contains a vector of weight 2: 114 sets, no solution; contains none: 27 sets, a solution in every case, each with increment 5 > 4 on the incidence matrix |
| `p3_search.py 3 4` | p = 3, order 12, all 171 classes of (A, B) | no solution (complete) |
| `p3_sample.py` | p = 3, order 24, the six pairs (H, ε) with H non-cyclic of order 8; 40 of the 171 classes, 8 seconds each | no solution; 36 or 37 classes refuted, 3 or 4 undecided per group. Not complete; the statement is Theorem 6, not this run |
| `p3_lp.py` | linear necessary conditions for a relation A with c = ±(1, 1, 1, 0), p = 3 | feasible in all 54 cases: Theorem 6 needs the relation B as well |
| `search_d.py`, `search_t.py` (`search_min_rows.out`, `search_F25_11.out`) | family, d = 4 (GR(4, 3), p = 13, r = 7, 8) and d = 5 (F_25, p = 11, r = 6–10); all pairs (subnet, class) | d = 4: failures at r = 8 (stage 9, excess 1), none at r = 7; d = 5: none for r ≤ 9, a failure at r = 10 (stage 11, excess 1); no failure without ∞ anywhere |

The table of §3 also uses the runs listed in [N1, §8].

## 8. Open

1. Stage 6 for d = 3, 4 (and d = 2) for difference matrices outside the family.
2. p = 3 with five or more rows.
3. The stages of sets of rows (§5), including 4-nets of rows over groups with d ≥ 2.
4. The orders 21, 39, 55, 57; the least r for d = 4 (7 or 8) and d = 5 (8, 9 or 10) in the family; the rows-only cases at odd orders below 20 listed in §6.

## 9. Corrections made in the second pass

1. **Theorem 5, (a) ⇒ (b), a gap.** The first version showed that F₁ (i-component 1) has degree ≤ 1 using ∂F₁ ∈ Λ_0(T), and said "the same for F₂". For F₂ (i-component z) the tuple ∂F₂ has i-component 1 and does not lie in Λ_0(T), so the argument does not transfer. Replaced by an argument for every element of Λ_1(K): dim Λ_0(T) = dim Λ_0(K) − w = dim Λ_0(K) − 1, which gives d(T) ≥ 4 if some element has degree ≥ 3.
2. **Theorem 5, minor.** "The a_{lm} are unique" holds only once f and g are fixed; t_i is shown to be independent of the choices. The independence of the sign rows is (I) ([CE, §2(D)]); "pairwise orthogonal" alone does not give it over F.
3. **Proposition 8, a gap.** In the case D₁ = D₂ the first version claimed that the leading vectors of F₁, F₂ cannot be proportional "since F₂ − αF₁ would have a largest degree ≢ −1". That is not a contradiction (F₂ − αF₁ may have a smaller degree ≡ −1). Fixed by replacing F₂ by F₂ − αF₁ and using the other case.
4. **§6, scope of "the smallest failure".** The first version stated that order 20 (and 5 classes, and p = 5 for stage 5) is smallest "among all nets of difference matrices over groups with a normal Sylow p-subgroup". The argument covers only centre-class failures. Rows-only failures are excluded below order 20 at the even orders (n = 12 by CT4), but at the odd orders below 20 they reduce to cases that are not settled in these notes (listed in §6), and a rows-only failure of a 4-net over a group with d ≥ 2 is not excluded in general. Stated so in §0 and §6. The same restriction applies to "p = 3: no failure at stage 5".
5. **§6, order 55.** "The family gives at most three rows there" is wrong for order 55: R = F_5 gives five rows; still fewer than the eight a failure in the family needs (Theorem 7(4)).
6. **§6, odd order in the family.** "A ring of characteristic a power of the prime divisors of d" replaced by the condition actually used (odd order, residue fields with at least six elements, a character of order d).
7. **§5(1).** The degree bound is also proved for r = 5, m = 1, p ≥ 7 ([DM, Theorem C], as quoted in CN); "open for r ≥ 5" corrected.
8. **§3, table.** d = 5, r = 16: the excess is exactly 4 (≥ 4 by [N1, Theorem 4′], ≤ 4 by Theorem 7(2)). The upper bound for the least r for general d now refers to [N1, Theorem 4] (proved); the general-position remark [N1, Remark (ii)] is not proved.
9. **Theorem 7(3).** The first version adapted VS2(1) without re-deriving it; the proof is now written out. It uses d ≥ 2 (so that c′ depends only on c) and the independence of the characters θ^{−1}(μ_i ·).
10. **Stated explicitly:** Theorem 5 gives excess exactly 1, w′ = 0 and W_1 = P_1 in the failing case; Lemma S implies dim U ≤ 1 for p = 3 (the step behind Theorem 6); fact (D) of §6 (three rows, the class ∞).

No error was found in Lemma S, in the implication (b) ⇒ (a) of Theorem 5, in Theorem 6 (given Theorem 5), or in Theorem 7(1), (2), (4).

**Third check (of the corrected passages only).** The new argument for Theorem 5 (a) ⇒ (b) (item 1), the independence of t_i from the choices (item 2), the case distinction of Proposition 8 (item 3) and the proof of Theorem 7(3) (item 9) were derived again line by line; no error was found. Two additions:

11. **§6, order 12.** The exclusion of a centre-class failure at order 12 cited Theorem 6 only, which covers four rows. Five rows do not occur over the dihedral group of order 12 (complete enumeration, Theorem CT4); this is now said. The statements "order 20 is the smallest order" and "5 is the smallest number of classes" remain restricted to centre-class failures, and "no failure for p = 3" to stage 5 (four rows and ∞) over Z_3 ⋊ H.
12. **Theorem 7(3).** After the replacement k_i ↦ k_i + γ_i(1)θ_i^{−1} the new γ_i(1) is 0; the formula for the new γ_i is now given.

- [M91a] G. E. Moorhouse, Bruck nets, codes, and characters of loops, Des. Codes Cryptogr. 1 (1991) 7–29; https://ericmoorhouse.org/pub/loop1.pdf.
