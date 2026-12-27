# Moorhouse's inequality without a group: the Howard–Myrvold net, the prime 2, and four rows over the non-abelian group of order 21

**Status.** Not peer reviewed, not formalised. Proofs by hand, below. Derivations and programs were made by AI (Claude, Anthropic). This is the second version: every statement of the first version was derived again line by line, independently, and every computation that is quoted as a result was repeated with programs written from the definitions only, without reading the programs of the first version (§6). The corrections made in the second pass are listed in §8. The literature that was read is listed in §7. Several statements here are known; they are marked as such, with the source. We do not claim priority for anything.

The note continues `centre-class-formula-and-excess.md` (cited as [N1]; Theorems 1–4, Proposition B) and `stage-five-criterion-and-small-cases.md` ([N2]; Lemma S, Theorems 5–7, Proposition 8). Notation as there: p a prime, F = F_p, a net of order n, d(·) the dimension of the space of F-relations of a set of classes, inc_T(i) = d(T ∪ i) − d(T); *stage* (K, i): inc_{K∖i}(i) ≤ |K| − 1, which is Moorhouse's inequality rank_p K − rank_p(K ∖ i) ≥ n − |K| + 1; the *excess* is the left side minus the right side. Theorem numbers continue those of [N2].

## 0. Results

| | statement | status |
|---|---|---|
| Theorem 9 | Any net, any field, any class i, T a non-empty set of other classes: inc_T(i) = dim(C_i ∩ C_T). If a group Γ of collineations fixes every class and every line of class i and is regular on the points of each line of class i, then (C_i ∩ C_T)/⟨**1**⟩ ≅ H¹(Γ, N_T). | proved; a restatement of [N1, Proposition B(1) and Theorem 1] |
| Lemma, Theorem 11 | A net with n central translations of one direction is the net of a difference matrix with its centre class. For n ≡ 2 (mod 4) no difference matrix over a group of order n has three rows. | **known** (Moorhouse 1991; Hall–Paige 1955, Drake 1979); proofs repeated because they are short |
| Corollary 12 | n ≡ 2 (mod 4): a net of order n with at least four classes has fewer than n central translations in every direction. So a net that violates the inequality for p = 2 ∥ n is never the net of a difference matrix with its centre class, and [N1, Theorem 1] applies to no such net. | immediate from the known statements |
| Proposition 10 | The Howard–Myrvold 4-net of order 10: for each of its four classes, the only collineation that fixes every line of that class is the identity (whether or not it is required to fix the other classes). | computation, two programs |
| §4 | The non-abelian group Z_7 ⋊ Z_3 of order 21 has a difference matrix with four rows (two orthogonal orthomorphisms); the matrix is printed. Its 5-net satisfies every stage for p = 7 and for p = 3. Five rows: not decided. | computation, two programs; the table of Evans (2013) records three rows |
| §4 | Order 55: six 6-nets (five rows and the centre class) of the family of [N1, §4] over Z_11 ⋊ Z_5 satisfy every stage for p = 11 and p = 5. | computation, two programs |
| §5 | Four rows without the centre class over Z_p ⋊ H with d ≥ 2: a question, not answered. | open |

**In one sentence.** For an odd prime p ∥ n all failures we know are created by the centre class of a group of n central translations, and are measured by H¹ of that group ([N1]); for p = 2 ∥ n such a group cannot exist in a net with four or more classes, so the failure of the Howard–Myrvold net is of the other kind: dim(C_i ∩ C_T) > |T| in a net that has no central translation at all.

## 1. The group-free form

Let 𝒩 be a net of order n with point set P, F any field, i a class and T a set of classes not containing i. In F^P let C_j be the span of the characteristic functions of the lines of class j, C_T = Σ_{j∈T} C_j, **1** the all-one function, X_j the set of lines of class j, and σ_i : F^P → F^{X_i} the map "sum over each line of class i". M_T = ⊕_{j∈T} F^{X_j}, and N_T is the kernel of the natural map M_T → C_T, the space of relations of T; so d(T) = dim N_T. A group Γ of collineations that fixes every class acts on F^P by (γf)(P) = f(γ^{−1}P), on M_T by permuting the lines, and M_T → C_T is Γ-equivariant, so N_T is an F[Γ]-module. H¹(Γ, N_T) is the first cohomology group of this module (crossed homomorphisms modulo principal ones).

**Theorem 9.** Let T ≠ ∅.

(a) inc_T(i) = dim(C_i ∩ C_T) = n − dim σ_i(C_T^⊥). The stage (T ∪ i, i) holds ⇔ dim(C_i ∩ C_T) ≤ |T|. The space C_i ∩ C_T contains **1**.

(b) Let Γ be a group of collineations fixing every class and every line of class i. Then C_i ∩ C_T ⊆ C_T^Γ, so inc_T(i) ≤ dim C_T^Γ. If moreover Γ is regular on the points of each line of class i (transitive, and only the identity fixes a point), then C_i ∩ C_T = C_T^Γ, the lines of each class j ≠ i form a regular Γ-set, and

inc_T(i) = dim C_T^Γ = 1 + dim H¹(Γ, N_T), (C_i ∩ C_T)/⟨**1**⟩ ≅ H¹(Γ, N_T).

*Proof.* (a) A relation of T ∪ i is a pair (f_i, f_T), f_i ∈ F^{X_i}, f_T ∈ M_T, whose images in F^P add up to 0. The projection to f_i has kernel N_T and image {f_i : the image of f_i lies in C_T}. The lines of class i are disjoint, so F^{X_i} → C_i is bijective and this image is isomorphic to C_i ∩ C_T. For the second form: C_i ∩ C_T = (C_i^⊥ + C_T^⊥)^⊥, C_i^⊥ = ker σ_i has dimension n² − n, and dim(ker σ_i + C_T^⊥) = n² − n + dim σ_i(C_T^⊥). Every class of T partitions P, so **1** ∈ C_T, and **1** ∈ C_i.

(b) The lines of class i are Γ-invariant, so C_i ⊆ (F^P)^Γ and C_i ∩ C_T ⊆ C_T ∩ (F^P)^Γ = C_T^Γ. If Γ is regular on each line of class i, the Γ-orbits on P are exactly these lines, so (F^P)^Γ = C_i and C_i ∩ C_T = C_T^Γ. Fix a line L of class i. Each line of a class j ≠ i meets L in one point; this bijection X_j → L commutes with Γ, so X_j is a regular Γ-set, F^{X_j} ≅ F[Γ], and M_T is a free F[Γ]-module of rank |T|. Hence H¹(Γ, M_T) = 0 and dim M_T^Γ = |T|. The exact sequence 0 → N_T → M_T → C_T → 0 gives

0 → N_T^Γ → M_T^Γ → C_T^Γ → H¹(Γ, N_T) → 0.

M_T^Γ consists of the families that are constant on each class, c_j on class j; such a family maps to (Σ_j c_j)·**1**. So the image of M_T^Γ is ⟨**1**⟩, N_T^Γ has dimension |T| − 1, and C_T^Γ/⟨**1**⟩ ≅ H¹(Γ, N_T). ∎

*What is and is not new here.* Part (a) is [N1, Proposition B(1)], and it is only rank–nullity. In part (b), a net with such a group Γ is the net of a difference matrix over Γ with centre class i (Lemma of §2, known), and then the formula is [N1, Theorem 1]. So Theorem 9 contains no new fact. What it records is the identification: **the quantity that H¹ computes in [N1] is dim(C_i ∩ C_T) − 1, and that quantity is defined for every net.** No hypothesis on p and n is used; p ∥ n enters only through the conjecture. For T = ∅ the formula of (b) is false (inc = 0).

What is not obtained: a cohomology theory for nets without a group in which (C_i ∩ C_T)/⟨**1**⟩ is an H¹ with a long exact sequence.

## 2. Central translations and the prime 2

A *central translation with direction i* of a net is a collineation that fixes every class and every line of class i. This is the definition of Moorhouse [M91b, §2] ("central or strict translation").

**Lemma (known).** In a net with at least three classes, a central translation with direction i that fixes a point is the identity. So the group Γ_i of all central translations with direction i acts semiregularly on the points of each line of class i, and |Γ_i| divides n. If |Γ_i| = n, the net is the net of a difference matrix over Γ_i, with centre class i and one row for each other class.

*Proof.* Take a second class a and coordinates (s, t) = (line of class i, line of class a). The map is (s, t) ↦ (s, π(t)), and it acts on the lines of a third class b by a permutation β with F_b(s, π(t)) = β(F_b(s, t)), where F_b(s, t) is the line of class b through (s, t). If the point (s_0, t_0) is fixed, then π(t_0) = t_0, so β fixes F_b(s, t_0) for every s; these are all lines of class b, so β = 1, and then π = 1 because t ↦ F_b(s, t) is injective. Now let |Γ_i| = n, so that Γ_i is regular on each line of class i and on the lines of each other class. Choose a point o_s on each line s of class i and a line J_j in each class j ≠ i, write the point g·o_s as (s, g), and define u_j(s) ∈ Γ_i by o_s ∈ u_j(s)·J_j. Then (s, g) lies on the line g u_j(s)·J_j. The lines a·J_j and b·J_l of two classes j ≠ l meet in the points (s, g) with u_l(s)^{−1}u_j(s) = b^{−1}a, so they meet in exactly one point for all a, b if and only if s ↦ u_l(s)^{−1}u_j(s) is a bijection. This is the setting of [N1, §1]. ∎

The last statement is in [M91b, §2] ("every net with the latter property is constructible in this way"), with references to Beth–Jungnickel–Lenz and Jungnickel.

**Theorem 11 (known: Hall–Paige 1955, Theorem 5; Drake 1979, Theorem 1.10).** Let n ≡ 2 (mod 4). No difference matrix over a group of order n has three rows.

*Proof.* Let |G| = 2m, m odd. G has a homomorphism χ onto Z_2: the sign of the left regular representation, in which an involution is a product of m transpositions. Multiply every column of a three-row matrix by the inverse of its first entry and index the columns by the second row; the rows become 1, id, u, where u and x ↦ x^{−1}u(x) are bijections of G. Then, in Z_2, Σ_x χ(x^{−1}u(x)) = Σ_x χ(x) + Σ_x χ(u(x)). Each of the three sums runs over all of G and equals m, so m ≡ 2m (mod 2), which is false for odd m. ∎

The general statements are: a finite group with a non-trivial cyclic Sylow 2-subgroup has no complete mapping (Hall and Paige [HP55, Theorem 5]), and for such a group of order s and odd t there is no 3 × st matrix over G whose rows have balanced differences (Drake [D79, Theorem 1.10], who notes that the first part of his proof is that of Hall and Paige). A group of order n ≡ 2 (mod 4) has a Sylow 2-subgroup of order 2. The corresponding fact for loops is used in [M91a, proof of Corollary 4.3], with a reference to Bruck (1951): a 3-net of order n ≡ 2 (mod 4) whose loop has a normal subloop of order n/2 cannot be extended by a single further line.

**Corollary 12.** Let n ≡ 2 (mod 4).

(a) In a net of order n with k ≥ 4 classes, |Γ_i| is a proper divisor of n for every class i.

(b) The net of a difference matrix over a group of order n, with its centre class, has at most three classes. Since the inequality holds for nets with at most three classes [M91a, Theorem 4.2], a net that violates the inequality for p = 2 ∥ n is not the net of a difference matrix with its centre class, for any choice of the class, and [N1, Theorem 1] applies to no violating net with p = 2.

*Proof.* (a) By the Lemma, |Γ_i| = n would give a difference matrix with k − 1 ≥ 3 rows. (b) follows from Theorem 11 and (a). ∎

*Remark.* The setting of [N1, §3] with p = 2 is G = Z_2 × H with |H| odd: the action is trivial (d = 1, as d divides p − 1), and by Theorem 11 there are at most two rows. So [N1, Theorems 2–4] say nothing for p = 2. For p odd the excess created by the centre class is at most d − 1 with d | p − 1 ([N1, Theorem 3]), and it needs a p′-element acting non-trivially on the Sylow p-subgroup.

Checked by complete search (`small_groups.py`): the cyclic and dihedral groups of orders 6, 10, 14 have no orthomorphism.

## 3. The Howard–Myrvold net

The net is the 4-net of order 10 given by the two orthogonal Latin squares printed on Moorhouse's page [HM-page]; its classes are the rows, the columns and the symbols of the two squares. For p = 2: d = 6, rank_2 = 34, each 3-subnet has rank 28, and for each class i, with T the other three classes, dim(C_i ∩ C_T) = 4 > 3 and dim σ_i(C_T^⊥) = 6. These are the only four violating pairs among the 28 pairs (K, i). For p = 5: d = 3 and no pair violates. (Recomputed; the ranks 34 and 28 are those stated on [HM-page].)

**Proposition 10** (computation). For each of the four classes i of the Howard–Myrvold net, the only collineation that fixes every line of class i is the identity. This holds for collineations that fix each of the other three classes, and also for those that permute the other three classes in any way.

*How it is computed.* Let the collineation fix every line of class i and map the classes a, b, c to a′, b′, c′. The image of one line of class a (10 choices) determines the images of its ten points, hence the map on the lines of class b, hence the image of every point. Each candidate is extended in this way and tested on all points and all classes: 10 candidates per direction if the classes are fixed, 60 in all. The enumeration is complete and does not use the Lemma. Result: only the identity, in all four directions.

So for this net Theorem 9(b) has no content, Γ_i = 1 for every i, and its failure is seen only by Theorem 9(a). It is also seen by transversals alone ([N1, Proposition B(2)]): the 3-subnets have 684, 880, 880, 880 transversals (omitting the rows, the columns, the first square, the second square), and in each case the differences of their profiles on the omitted class span a space of dimension exactly 6 = n − 4 over F_2. (This was computed in the first derivation of [N1] and is recomputed here.)

We did not compute the full collineation group of the net.

## 4. The odd orders below 63

**Why these orders.** The smallest odd order at which [N1] and [N2] give a failure is 63. In the setting of [N1, §3] (a normal Sylow p-subgroup of order p), a failure created by the centre class needs a group G = Z_p ⋊ H, p ∤ |H|, acting on Z_p through a character of order d ≥ 2 (d = 1 gives none, [N1, Theorem 3]). For odd n < 63 with p ∥ n this leaves d odd, d | p − 1, d | n/p: the groups Z_7 ⋊ Z_3 (21), Z_13 ⋊ Z_3 (39), Z_11 ⋊ Z_5 (55), Z_19 ⋊ Z_3 (57). By [N1, Theorem 3(c)], if the stage (K, i) of the rows holds, the stage (K ∪ ∞, i) at a row i can fail only if r ≥ 5 (for d = 3 and for d = 5). So one needs difference matrices with at least five rows over these groups. (For the other prime divisor of these orders the Sylow subgroup is not normal, and only [N1, Theorem 1] is available; the computations below treat both primes.)

*Five rows, d = 3: what a failure would look like.* Let r = 5, d = 3, and suppose (K, i) holds and (K ∪ ∞, i) fails. In the notation of [N1, Theorems 2, 3]: c ≥ 2, and 4 ≥ inc_T(i) ≥ w′ + w + (w + c − 1) + (w + c − 2) ≥ 4, so w′ = 0, W_0 = the constants, c = 2, dim W_1° = dim W_1 = 2, dim W_2 = 1, and the excess is exactly 1.

**Order 21, four rows.** G = Z_7 ⋊ Z_3 = {(h, z) : h mod 3, z mod 7} with (h, z)(h′, z′) = (h + h′, 2^{h′}z + z′). The following is a difference matrix with four rows over G: the rows are 1, id, u_3, u_4, the columns are indexed by x ∈ G in the order (0,0), (0,1), …, (0,6), (1,0), …, (2,6), and an entry (h, z) is written hz.

| x | 00 01 02 03 04 05 06 | 10 11 12 13 14 15 16 | 20 21 22 23 24 25 26 |
|---|---|---|---|
| u_3(x) | 00 26 10 05 15 25 20 | 14 04 11 24 12 22 01 | 02 03 23 06 13 21 16 |
| u_4(x) | 00 16 21 10 13 02 26 | 01 20 05 03 24 11 15 | 06 22 04 25 14 23 12 |

So u_3 and u_4 are two orthogonal orthomorphisms of G, and ω(Z_7 ⋊ Z_3) ≥ 2 in the notation of Evans [E13] (ω(G) = the largest number of pairwise orthogonal orthomorphisms; a difference matrix with r rows is the same as r − 2 of them). The matrix was found by a SAT solver in the first derivation (`first/frob_dm.py`, 35 seconds); the second pass checked, with its own program, the group axioms, the difference-matrix property for all pairs of rows, and the net axioms of the 5-net (four rows and the centre class) for all 10 pairs of classes.

Ranks of the 5-net and all its subnets (32 sets of classes, 75 pairs (K, i), for each of the two primes; both divide 21 exactly once):

| p | d(four rows) | d(all five classes) | rank_p | largest excess | violating pairs |
|---|---|---|---|---|---|
| 7 | 3 | 4 | 101 | 0 | 0 |
| 3 | 3 | 7 | 98 | 0 | 0 |

For p = 7 every set of s classes has d = s − 1: only the constant relations. For p = 3 the centre class has inc = 4 = r, so the stage (K ∪ ∞, ∞) holds with equality; this agrees with [N1, Theorem 1], since N_K consists of the constant relations, a trivial module of dimension 3, and dim Hom(G, F_3) = 1 gives dim H¹(G, N_K) = 3 (for p = 7, Hom(G, F_7) = 0 and inc = 1).

**Order 21, five rows.** Not decided. The SAT search of the first derivation did not finish in 420 seconds; it was not continued and not repeated in the second pass. Searches restricted to matrices with a symmetry find nothing, for the following reason.

*Remark.* Let φ ≠ 1 be an automorphism of G = Z_7 ⋊ Z_3. There is no difference matrix 1, id, u_3, u_4 over G with u_k ∘ φ = φ ∘ u_k for k = 3, 4. *Proof.* Aut(G) is the group AGL(1, 7) acting by conjugation, so the subgroup Fix(φ) has order 3 or 7. Each u_k maps Fix(φ) into itself. If |Fix(φ)| = 3, the four rows restricted to the columns in Fix(φ) form a difference matrix with four rows over Z_3, which does not exist (the orthomorphisms of Z_3 are x ↦ 2x + c, and no two of them are orthogonal). If |Fix(φ)| = 7, then φ is conjugation by an element τ of order 7 and Fix(φ) = P = ⟨τ⟩; the φ-orbits outside P are the two cosets hP, h²P, so each u_k permutes P and permutes {hP, h²P}. If u_k fixed hP, then x^{−1}u_k(x) ∈ P for the 14 elements x of P ∪ hP, a contradiction; so u_3 and u_4 both exchange hP and h²P, and then u_3(x)^{−1}u_4(x) ∈ P for the 14 elements x of P ∪ hP, a contradiction. ∎ (Three rows with such a symmetry do exist; first derivation, `first/frob_dm_21.out`.)

**Orders 39 and 57.** Three rows exist over Z_p ⋊ Z_3 (the family of [N1, §4] with R = F_3; also Quinn's theorem as quoted in [E13, Theorem 28]: ω(G) ≥ min(ω(H), ω(G/H)) for H normal in G, which gives ω ≥ 1). For four rows the SAT search of the first derivation neither found a matrix nor excluded one in 170 seconds for each order; not repeated.

**Order 55.** Five rows over Z_11 ⋊ Z_5 exist: the family of [N1, §4] with R = F_5 (Quinn's theorem gives the same number, min(ω(Z_11), ω(Z_5)) = 3). Inside the family a failure needs r ≥ d + 3 = 8 rows ([N2, Theorem 7]), so none is expected with five. Computed in the second pass for six matrices of the family (k_i = 0; k_i = t_i/θ(μ_0 j); k_i random; two each), all 64 sets of classes and 186 pairs (K, i) of each 6-net:

| k_i | p = 11: d(five rows), d(with centre) | p = 5: d(five rows), d(with centre) | violating pairs |
|---|---|---|---|
| 0 | 10, 11 | 10, 15 | 0 |
| t_i/θ(μ_0 j) | 8, 9 | 10, 15 | 0 |
| random | 7, 8 | 10, 15 | 0 |

The first derivation computed six other matrices of the same three kinds for p = 11, with the same values and no violation. Difference matrices with five rows over Z_11 ⋊ Z_5 outside the family were not examined.

**Conclusion for odd orders.** The smallest odd order with a known failure remains 63. Whether stage 6 can fail for d = 3 outside the family is not decided; at order 21 it depends on the existence of a difference matrix with five rows over Z_7 ⋊ Z_3.

## 5. Four rows without the centre class (open)

By [N1, Theorem 2(3)], for a set K of four rows over G = Z_p ⋊ H (p odd, p ∤ |H|, θ of order d) and i ∈ K, the stage (K, i) is w′ + Σ_{a mod d} dim W_a ≤ 3. For d = 1 and H = 1 this is the stage k = 4 for the nets of 4 × p difference matrices over Z_p, which is proved in the note `difference-matrix-nets.md` of the repository *projective-planes-moorhouse-rank-conjecture* (Theorem A there, p ≥ 7; smaller primes by classification); for d = 1 and general H see [N2, §5(1)]. For d ≥ 2 we have no proof and no counterexample:

**Question.** Let p be odd, G = Z_p ⋊ H, p ∤ |H|, d ≥ 2. Does every stage of at most four rows without the centre class hold?

Evidence: no stage of rows alone fails in any net computed for [N1], [N2] and this note, including the SAT-generated matrix of order 21 above, which does not belong to the family. For three rows the answer is yes for every net [M91a, Theorem 4.2]. If the answer is yes for four rows, then by [N2, Theorem 5] a 5-net consisting of four rows over such a group and the centre class violates the inequality at a row exactly in the cases described there (d = 2 and the condition of that theorem).

In all nets computed for [N1], [N2] and this note with p odd, every violating pair (K, i) has the centre class in K. A net with p odd, p ∥ n, and a violating pair that does not involve a class of central translations is not known to us.

## 6. Computations

Second pass, in `code/group-free/`. The programs were written from the definitions, without reading the programs of the first derivation; they use only the data files. One thread; each takes between a few seconds and about a minute.

| program | output | content |
|---|---|---|
| `ff.py` | | rank and null space over F_p, with a self-test |
| `nets.py` | | net axioms, incidence matrices, d(S) for all sets of classes (from one null space; selected sets also from their own incidence matrices), all stages |
| `order21_check.py` | `order21_check.out` | §4, order 21: group axioms, difference matrix (`order21_four_rows.txt`), net axioms, all d(S) and stages for p = 7 and p = 3; Theorem 9(a) in both forms for every class |
| `hm_check.py` | `hm_check.out` | §3: the squares (`howard_myrvold_squares.txt`, taken from [HM-page]), ranks and stages for p = 2 and p = 5, Theorem 9(a) in both forms, Proposition 10 in both versions, transversals and their profiles |
| `order55_check.py` | `order55_check.out` | §4, order 55 |
| `small_groups.py` | `small_groups.out` | no orthomorphism for the cyclic and dihedral groups of orders 6, 10, 14 (complete search); controls: 19, 2 and 6336 normalised orthomorphisms for Z_7, Z_2², and the dihedral group of order 12, as in [E13, Table 2] |

First derivation, in `code/group-free/first/` (needs `python-sat` for `frob_dm.py`):

| program | output | content |
|---|---|---|
| `frob_dm.py p d r [seed] [s t]` | `frob_dm_21.out`, `frob_dm_39_57.out`, `frob_dm_small.out`, `frob_dm_7_3_r4.json` | SAT search for difference matrices with r rows over Z_p ⋊ Z_d, optionally invariant under an automorphism; ranks and stages of a matrix found |
| `order55.py` | `order55.out` | six matrices of the family of order 55, p = 11 |
| `hm_translations.py`, `hm_structure.py` | `hm_translations.out`, `hm_structure.out` | Proposition 10 (classes fixed); dim(C_i ∩ C_T) and transversal profiles |
| `fam.py` | | library of the first derivation |

The lines "undecided after … s" in `frob_dm_21.out` and `frob_dm_39_57.out` were written by hand after stopping the runs. All programs of both passes were run again in this folder; `frob_dm.py 7 3 4` reproduces the stored matrix.

The two passes agree in every number that both computed.

## 7. Literature

Read in full text for this note:

- [HP55] M. Hall, L. J. Paige, *Complete mappings of finite groups*, Pacific J. Math. 5 (1955) 541–549, [journal page](https://msp.org/pjm/1955/5-4/p07.xhtml). Theorem 5: a finite group whose Sylow 2-subgroup is cyclic (and non-trivial) has no complete mapping.
- [D79] D. A. Drake, *Partial λ-geometries and generalized Hadamard matrices over groups*, Canad. J. Math. 31 (1979) 617–627, [doi:10.4153/CJM-1979-062-1](https://doi.org/10.4153/CJM-1979-062-1). Section 1: Theorem 1.10 and Corollary 1.11.
- [E13] A. B. Evans, *A class of orthogonal latin square graphs*, Australas. J. Combin. 57 (2013) 189–216 (open access at the journal's site). Section 4 and Table 2 (groups of order at most 23): for Z_7 ⋊ Z_3 the number of orthomorphisms is 39,372,127,200 and the entry for ω is "≥ 1"; for Z_21 it is "≥ 4". Theorem 15 (Hall–Paige), Theorem 28 (Quinn 1999). The text says that, apart from small groups and quotient constructions, very little is known about ω(G) for non-abelian G (Problem 13 asks for better lower bounds), and that Lazebnik and Thomason (2004) computed ω(G) for the abelian groups of order at most 16.
- [M91a] G. E. Moorhouse, *Bruck nets, codes, and characters of loops*, Des. Codes Cryptogr. 1 (1991) 7–29, [author's version](https://ericmoorhouse.org/pub/loop1.pdf): Theorem 4.2, Corollary 4.3, and the remark in Section 3 that nets of difference matrices admit a group of n central translations with a common direction.
- [M91b] G. E. Moorhouse, *Codes of nets with translations*, in: Advances in Finite Geometries and Designs, Oxford Univ. Press, 1991, 327–336, [PDF](https://ericmoorhouse.org/pub/james.pdf): Section 2 (central translations; nets with n of them and difference matrices).
- [HM-page] G. E. Moorhouse, *The Howard–Myrvold 4-net of order 10*, [page](https://ericmoorhouse.org/pub/howard_myrvold.html): the two squares and the ranks 34 and 28.

Abstract only, or searched only:

- R. Pan, R. J. R. Abel, Y. A. Bunjamin, T. Feng, X. Wang, M. Zhang, *Difference matrices with four rows over generalized dihedral groups*, J. Combin. Des. 30 (2022) 298–314: generalized dihedral groups and the non-abelian groups of order 16.
- R. Pan, R. J. R. Abel, Y. A. Bunjamin, T. Feng, T. J. Tsang Ung, X. Wang, *Difference matrices with five rows over finite abelian groups*, Des. Codes Cryptogr. 90 (2022) 367–386: abelian groups.
- A. B. Evans, *On orthogonal orthomorphisms of cyclic and non-abelian groups. II*, J. Combin. Des. 15 (2007) 195–209: Z_{3n}, dihedral groups of doubly even order, linear groups.
- A. Keita, I. Shapiro, *Transitive sets of mutually orthogonal Latin squares*, [arXiv:2601.22205](https://arxiv.org/abs/2601.22205): searched by a text query only, not read. Its table of known sets of squares of order 21 lists sets of 4 and 5 squares with an autotopy group of order 21; the query found no mention of the non-abelian group of order 21.

Not obtained: A. B. Evans, *Orthogonal Latin Squares Based on Groups*, Springer, 2018 (the monograph announced in [E13] for the details of its Table 2); A. B. Evans, *On orthogonal orthomorphisms of cyclic and non-abelian groups*, Discrete Math. 243 (2002) 229–233; F. Lazebnik, A. Thomason, *Orthomorphisms and the construction of projective planes*, Math. Comp. 73 (2004) 1547–1557; K. A. S. Quinn, *Difference matrices and orthomorphisms over non-abelian groups*, Ars Combin. 52 (1999) 289–295; the tables of difference matrices in the *Handbook of Combinatorial Designs*.

We found no difference matrix with four rows over Z_7 ⋊ Z_3, and no value or bound for ω(Z_7 ⋊ Z_3) other than "≥ 1", in the literature we read. Because the sources listed as not obtained are the ones most likely to contain such a result, this is a statement about our reading only. We found no statement on the central translations of the Howard–Myrvold net.

## 8. Corrections made in the second pass

1. **Theorem 11 is known.** The first version presented the non-existence of three-row difference matrices for n ≡ 2 (mod 4) as a theorem of the note with a remark on Hall–Paige. It is Hall–Paige's Theorem 5 and Drake's Theorem 1.10 for these orders, and the Lemma on nets with n central translations is in [M91b]. Both are now stated as known, with the sources read; what remains is Corollary 12.
2. **Theorem 9.** T ≠ ∅ is needed in (b) (it was stated only in part (c)). Part (a) is [N1, Proposition B(1)]; said so. The statement holds over any field and without p ∥ n; said so. The module structure of N_T and the meaning of "regular" are now defined.
3. **Theorem 11(d) of the first version** ("for p = 2 and any G = Z_2 ⋊ H the centre class creates no failure, whatever the order") was correct but empty: p ∤ |H| forces n ≡ 2 (mod 4), where there are at most two rows. Replaced by the Remark of §2.
4. **§4, the range of [N1, Theorem 3(c)].** The first version said that with four rows and d = 3 "no stage can fail unless a stage of rows alone fails". Theorem 3(c) concerns the stages (K ∪ ∞, i) at a row i; it does not cover the stage (K ∪ ∞, ∞). The statement is now restricted to rows. (In the matrix of order 21 every stage holds.)
5. **§4, "stage 5 holds with equality".** True for p = 3 at the centre class only (inc = 4); for p = 7 every increment is 1.
6. **§5.** The first version said that for d = 1 and H = 1 the stage of four rows is "Moorhouse's conjecture for 4-nets of prime order coordinatised by Z_p, which is open", and concluded that a proof for all Z_p ⋊ H would contain an open case. That case is treated in the note `difference-matrix-nets.md` cited in §5 (Theorem A), as [N2, §5(1)] already says. The conjecture "R4" of the first version is now a question for d ≥ 2.
7. **Proposition 10** was computed in the first version for collineations fixing every class. The second pass also allows the other three classes to be permuted; the result is the same.
8. **Order 55.** The prime 5 (which also divides 55 exactly once) was added.
9. The summary of [N2] in the first version (its §4, "a corrected picture") was removed; it repeated [N2, §6] with hypotheses that are not needed for at most three rows.

No error was found in the proofs of Theorem 9, the Lemma and Theorem 11, and no computed number of the first version was changed.

## 9. Confidence

Theorem 9, Lemma, Theorem 11, Corollary 12: 98 % (short proofs, derived twice; Theorem 11 is in the literature). Proposition 10: 98 % (two programs, complete enumeration). The four-row matrix of order 21 and its ranks: 99 % (two programs). Order 55: 97 %. "No four-row matrix over Z_7 ⋊ Z_3 in the literature": 65 %, see §7. The Question of §5: we lean to yes, without an argument.

## 10. Open

1. Does Z_7 ⋊ Z_3 have a difference matrix with five rows? What is ω(Z_7 ⋊ Z_3)? Four rows over Z_13 ⋊ Z_3 and Z_19 ⋊ Z_3?
2. The Question of §5.
3. A net with p odd, p ∥ n, and dim(C_i ∩ C_T) > |T| in which no violating pair involves a class of central translations.
4. The full collineation group of the Howard–Myrvold net.
