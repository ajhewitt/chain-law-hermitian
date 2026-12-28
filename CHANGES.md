# Changes

## Version 2.3 (in preparation)

Section 5 and Appendix D are rewritten, and shorter. The rest is that of version 2.2, apart from the sentences that speak of Section 5. Every statement that version 2.2 numbered keeps its number, except Lemma D.8, which is gone; Remark 5.1 and Lemmas D.2 to D.4 are new.

- Theorem 6: the condition (H) on the state space is gone. Under Axioms 2, 4 and 7 of Cassinelli and Lahti the chain law holds for all b ≤ a in an atomistic orthomodular lattice of propositions. The reason: to filter by a and then to test b is certain where b is certain, so it is at least b (Lemma D.1); the same holds for a ∧ b^⊥, and the two together are a. The theorem has three parts instead of five; the part on the faces of the state space is left out.
- After Theorem 6: the proof uses only the condition (F1) of a filter, and the purity (P1) for the chain law of p; repeatability and ideality follow. In finite dimension the symmetry of the transition probabilities can take the place of the purity (*Filters leave pure states pure*).
- Corollary 7: the state space is no longer assumed to have finite dimension. This follows.
- Corollary 8: in infinite dimension the model is the standard one, too, with the density operators as states.
- Remark 5.1 compares filters with the compressions of Alfsen and Shultz and of Foulis. The remark on (H) that stood there is gone. Its part (ii) lacked a hypothesis, that each face is the closed convex hull of its pure states; nothing else in the paper used it.
- Remark 5.2: the two conditions that can stand in for Axiom 4 in Theorem 6 are simpler.
- Example 5.3: parts (d) and (e) and the space on c₀ are left out.
- Section 5, after Corollary 8: the topological way to the standard model when the state space has finite dimension (Haapasalo, Lahti and Pellonpää). Section 6: the theorem of Alfsen and Shultz on the state spaces of Jordan algebras, as given by Barnum, Müller and Ududec; one of its conditions follows from the others, and filters for the pure states are enough.
- Abstract, introduction, Remark 3.6, Example 3.7 and conclusions: adapted to this.
- Bibliography: Alfsen and Shultz (2003), Barnum, Müller and Ududec (2014), Foulis (2005), Haapasalo, Lahti and Pellonpää (2026), Hewitt (*Filters leave pure states pure*), Jenčová and Pulmannová (2021); James (1964) is no longer cited.
- Seventeen references that were only named are left out: Bugajska (1974), Caticha (1998), Cirelli and Cotta-Ramusino (1973), Cirelli, Cotta-Ramusino and Novati (1974), Goyal, Knuth and Skilling (2010), Gudder and Piron (1971), Guz (*A non-symmetric transition probability*, 1980), Holland (1980), Joshi (2011), Kelly (1979), Lahti and Mączyński (1987), Litvinov (2007), Mączyński (1973), Morash (1971), Palais (1968), Wilbur (1977) and Zabey (1975). With them go the paragraph on amplitudes in Section 6 and a sentence on Markov chains after Proposition 4.10.

## Version 2.2 (December 2026)

Every theorem, lemma, proposition, example, remark, appendix and equation that version 2.1 numbered keeps its number.

- Remark 3.6, at its end: without orthomodularity the proof of Theorem 1 still gives φ with (i)–(iii) when p is defined on the lines and on the subspaces P with V = P ⊕ P^⊥; the finite sequences over ℚ with the standard form are an example.
- Section 6, *Transition probability spaces*, at its end: Zhong's transition probability spaces have the chain law among their axioms and a symmetric transition probability; he obtains an orthomodular space from four mutually orthogonal states and asks how its division ring relates to ℝ and whether the transition probability is the standard one over a complex Hilbert space. His axioms give (T1)–(T3), and Remark 3.6 answers both questions. Bibliography: Zhong (2015).
- The companion paper on projective planes is cited with the numbers of its version 2.2, whose DOI the bibliography now gives: Theorem 7 and Corollary 8 (they were Theorem 9 and Corollary 10) and Theorem 9 (it was Theorem 11). Its results on the maximum in place of the sum, which its version 2.2 leaves out, are no longer cited: the sentence on planes that are not Moufang in the introduction and the sentence on triangle buildings in Section 4 are removed, with the clause on the maximum in Section 7; the values t/3 and 1/(3t) in Section 4 rest on Example 4.4 and Appendix E, without the citation.
- `.zenodo.json`: version 2.2. The description is the current abstract alone; the link to the PDF, the contents of the record and the companion paper's DOI are in the notes, and the companion paper is listed as a cited work.

## Version 2.1 (December 2026)

Every theorem, lemma, proposition, example, remark, appendix and equation that version 2 numbered keeps its number.

- In the paragraph after Proposition 4.10: Proposition 4.10(b) is detailed balance with the weights g², its cycle condition is that of Kolmogorov's criterion for Markov chains, and −ln Π satisfies Joshi's reversibility in order of magnitude; the maximum allows asymmetry between two lines but no direction around a cycle. Bibliography: Joshi (2011), Kelly (1979), Kolmogoroff (1936).
- Section 4, at its end: a new Proposition 4.11. A transition possibility is symmetric exactly when it is c₀(q(v)⁻¹q(v_P)) for a non-archimedean absolute value c₀, possibly trivial, and it is always so when the value group of its scale is dense. The paragraph after it: over ℚ(t), for a diagonal form whose coefficients have positive lowest terms, the t-adic transition possibility is the limit of p_s^{σ/ln(1/s)}, where p_s is the transition probability of the embedding t ↦ s; this is the passage that Litvinov calls the Maslov dequantization. Over ℚ there is no such family. Appendix C: the proof of Proposition 4.11. One sentence each in the introduction and the conclusions. Appendix E and `anc/`: the script `chain_law_orders.py` and its recorded run. Bibliography: Litvinov (2007).
- In the paragraph after Proposition 4.11: on the space of Example 4.4 the product formula ties Π_{N_1} to the Born weight, p(x,y) Π_{N_1}(x,y) ∏_{ℓ≠3} |r|_ℓ = 1 with r = p(x,y), and Π_{N_1} is the only transition possibility on that space with this property.
- Section 6, a new paragraph after *Transition probability spaces*: Caticha derives the sum and product rules for complex amplitudes from the consistency of combining setups in parallel and in series, and Goyal, Knuth and Skilling derive complex arithmetic, Feynman's rules and the squared modulus from a pair of real numbers for each sequence of outcomes. Theorem 1 fixes no number of real components and leaves ℝ, ℂ and ℍ; their reciprocity condition is an assumption on the pairs, whose counterpart here, the Hermitian symmetry of the form, is assumed, while the symmetry of transition probabilities follows from the chain law in dimension at least 3 (Corollary 3) and can fail in dimension 2 (Example 3.1). Bibliography: Caticha (1998), Goyal, Knuth and Skilling (2010).
- Title page: the affiliation gives the city, Boston, MA, USA; the Mathematics Subject Classification (2020) and keywords are added.
- Abstract: shortened to at most 250 words, for journal submission.
- A section *Statements and Declarations* before the bibliography: funding, competing interests, data and code availability, and the use of AI tools.
- Bibliography and *Code availability*: the companion paper and this repository are cited by the DOIs of their Zenodo records for all versions, 10.5281/zenodo.25033319 and 10.5281/zenodo.25033266.
- Lemma 4.1: its four conditions are displayed on two lines, so that they fit a narrower page.
- `sn/`: the paper in Springer Nature's journal template, generated from the source by `sn/make_sn.py`, with the class file `sn-jnl.cls` from Springer Nature's template package of December 2024.

## Version 2 (December 2026)

Every theorem, lemma, proposition, example, remark, appendix and equation that version 1 numbered keeps its number.

- Section 4, at its end: a paragraph on symmetry and a new Proposition 4.10. A transition possibility need not be symmetric, but its asymmetry is a factor g(y)/g(x) that cancels along every cycle of lines; where the value group is discrete and both types of lines occur, the reversal t ↦ 1/t of the gauges reverses each transition possibility, and t = 1 gives the only symmetric one.
- Appendix C, at its end: the proof of Proposition 4.10.
- One sentence each in the abstract, the introduction and the conclusions; in the paragraph after Proposition 4.10, a pointer to Propositions 5.5 and 5.6 of the companion paper.
- Appendix E and `anc/`: the script `chain_law_symmetry.py` and its recorded run.
- Bibliography: the entry for the companion paper gives the address of its repository.
