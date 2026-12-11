Ancillary files for
A. Hewitt, Transition probabilities with the chain law fix the scalars of a Hermitian space (2026).

Appendix E of the paper says what each script checks. Each script's docstring gives the details.

  chain_law_examples.py           Examples 3.1-3.4, the elimination in the proof of Lemma A.6, and the
                                  identities of Appendix A on Born weights over Q, Q(i), Q(sqrt2) and
                                  the rational quaternions.
  chain_law_additions_check.py    Example 3.7 (Part G). Its Parts O and H concern the companion paper,
                                  "Transition probabilities on orthocomplemented projective planes".
  chain_law_examples_extra.py     The transition probability of Example 3.1 with p(x, y) = 1/3 and
                                  p(y, x) = 1/2, and the automorphism of Example 3.4 that exchanges the two
                                  transition probabilities.
  chain_law_maximum.py            Section 4: the gauges N_t of Example 4.4, the identities and inequalities
                                  of Lemmas C.4 and C.5 and Theorem 4(c), and the facts about zeros used in
                                  Example 4.5.
  chain_law_gauges.py             Propositions 4.6 and 4.7: the gauges N_{c,t} with a given scale at the
                                  prime 3 on two forms, maps defined by their values on a basis, and the
                                  counting step in the proof of Proposition 4.7.
  chain_law_weights.py            Theorem 5 and Example 4.9: the law of the whole of Example 4.9, its
                                  values and failures, the weight that Lemma C.3 builds from a map, and the
                                  inequalities of Theorem 5(c).
  chain_law_symmetry.py           Proposition 4.10: Pi_N = Pi_{N_c} g(y)/g(x) with Pi_{N_c} symmetric, the
                                  identity Pi(x,y) g(x)^2 = Pi(y,x) g(y)^2, equal products forward and
                                  backward along cycles of lines, the reversal by t -> 1/t, lines of different
                                  types that are not orthogonal, and the symmetry of the Born weight.
  chain_law_orders.py             Proposition 4.11 and the discussion after it: over Q(t), the t-adic size of
                                  q(v)^{-1} q(v_P) as a transition possibility, the gauges with a twist by
                                  type, and the limit of the transition probabilities of the
                                  specializations t -> s; with controls where the hypotheses fail.
  ball_model_check.py            Example 5.3: the algebra of parts (a)-(c) for X = l^4 in R^3, the
                                  asymmetry of the transition probability for l^4, and, exactly, what
                                  fails for the balls of l^1 and l^infinity in R^3.
  *_run.txt                       the recorded output of each script.

All scripts but ball_model_check.py use exact arithmetic, apart from one check of a rate of
convergence in chain_law_orders.py, which uses floating point. chain_law_examples.py and
chain_law_additions_check.py need Python 3 and the library SymPy, ball_model_check.py needs Python 3
with NumPy and SymPy, and the other six need only Python 3. Run them from this folder:

  python3 -I -B chain_law_examples.py
  python3 -I -B chain_law_additions_check.py
  python3 -I -B chain_law_examples_extra.py
  python3 -I -B chain_law_maximum.py
  python3 -I -B chain_law_gauges.py
  python3 -I -B chain_law_weights.py
  python3 -I -B chain_law_symmetry.py
  python3 -I -B chain_law_orders.py
  python3 -I -B ball_model_check.py

chain_law_examples_extra.py, chain_law_maximum.py, chain_law_gauges.py, chain_law_weights.py,
chain_law_symmetry.py, chain_law_orders.py and ball_model_check.py also take the option --mutate,
which alters the claims they check; they must then report failures.

The scripts check identities on examples. They do not test the proofs.
