# Programs for "The Absolute Shtuka on Discrete Terms"

Christian Horstmann, *The Absolute Shtuka on Discrete Terms: A candidate object through the division of one by seven,
with two legs at level seven and one at level nine* (2026), version 6. doi:10.5281/zenodo.25505048. ORCID 0009-0006-8623-9937.

These programs check the finite statements of the paper, in the order of its Section 14 (Verification). Each program
opens with a docstring that names the statements it checks, by the paper's numbering, and states what it computes and
in which arithmetic. Where a program prints a label from an earlier numbering of the statements, or writes the step V
of the paper as U, its docstring gives the correspondence. The programs written for version 1 cite its identifier,
doi:10.5281/zenodo.25237676, and two of them, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`
and `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, name Theorem 7.6 by its label in version 1,
Remark 7.6. The two programs added in version 3, whose names begin with `front_matter_`, check the front matter, the
three sections added in version 3, one before the Overview and two after it; they cite the identifier of all versions, doi:10.5281/zenodo.25237675. The two programs added in version 5, `section_11_the_chords_at_every_place.py` for Proposition 11.5 and `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` for the statement on the identity of a repeated step in the logical definition, cite the same identifier. The six programs added in version 6, `section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py` and `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py` for Lemmas 2.19 and 2.20 and Theorems 2.21 and 2.22, `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` for Proposition 6.8 and `front_matter_the_marks_carry_the_product_formula_at_every_place.py` for the statement on the product formula in the logical definition, and `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py` and `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py` for the proof of Theorem 7.3, cite it too.

## Requirements

- Python 3. The runs reported below used Python 3.9.6.
- sympy (1.14.0) and numpy (2.0.2); scipy (1.13.1) for
  `section_2_second_program_the_figures_at_nine_and_729_marks.py`; mpmath (1.3.0, installed with sympy) for
  `section_2_second_program_the_switches_the_premises_and_the_middle.py`.
- pytest (8.4.2), optional: the eight programs that define tests, the four of the front matter, the two of Section 2.8, `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` and `section_11_the_chords_at_every_place.py`, also run under pytest.

```
python3 -m pip install sympy numpy scipy
```

The programs read no files and write none. `walk_library_zeta28_and_frames.py` is a helper module, imported by
`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`; it must lie in the same folder and is not run on its
own. Random samples use fixed seeds, except in one check of
`sections_6_to_11_the_statements_in_exact_arithmetic.py`, an identity that holds for every pair and whose printed
output does not depend on the sample.

## How to run

One program:

```
python3 section_2_the_length_law_and_the_staircase.py
```

Every program, from this folder, each output kept beside its program and the exit status printed:

```
for f in section_*.py sections_*.py front_matter_*.py; do python3 "$f" > "${f%.py}.out" 2>&1; echo "$? $f"; done
```

Every output is the same from run to run apart from the times printed.
With sympy 1.13 or later, `sections_6_to_11_the_statements_in_exact_arithmetic.py` prints a SymPyDeprecationWarning
(ordered comparisons with modular integers) on stderr; it is raised inside sympy's factorization routine and does not
affect the results.

The ten programs that define tests also run under pytest, with the same checks:

```
python3 -m pytest front_matter_*.py section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py section_11_the_chords_at_every_place.py section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py
```

## What exit status 0 means

- Thirty-eight programs exit with status 0 exactly when every check they count holds, and with a nonzero status otherwise. A few also print observations that are not counted; their docstrings say which lines these are.
- Four programs print each check as HOLDS or FAILS and exit with status 0 in every case: `section_5_the_rank_two_drinfeld_modules_counted_by_degree.py`, `section_6_the_frame_classes_and_their_axes.py`, `section_8_the_division_identity_at_every_divisor_prime_to_ten.py`, `section_11_the_ring_of_nine_and_the_levels_with_six_units.py`. For these a run is clean when no line reads FAILS.
- Three programs print their results without a verdict and exit with status 0 whatever the results are: `sections_4_5_second_program_the_step_on_andersons_motive.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`. Each printed line is to be read against the statement it names.

In the runs reported below every program exited with status 0, no printed check reported a failure, and the results
printed by the last three programs agree with the statements they name.

## Programs and runtimes

Runtimes were measured on one machine (Intel Xeon W-2140B, 3.2 GHz), one program at a time, all on 21 December 2026 for version 6, with every program exiting with status 0.
Programs whose names contain `second_program` are the independent programs described in the next section.

| Program | Statements checked | Runtime |
|---|---|---|
| `section_2_the_length_law_and_the_staircase.py` | Proposition 2.10, Theorem 2.11, Corollary 2.12, Proposition 2.13 and Remark 2.14 | 78 s |
| `section_2_second_program_the_statements_of_the_figure.py` | Lemma 2.4, Propositions 2.5, 2.8 and 2.9, Theorem 2.7, Theorem 2.11, Corollary 2.12, Propositions 2.13, 2.15, 2.16 and 2.17, Proposition 9.13, and Propositions 10.3 and 10.4 | 15 s |
| `section_2_second_program_the_complete_figures_and_the_premises.py` | Definition 2.6 and Propositions 2.5, 2.8, 2.9, 2.10, 2.15, 2.17 and 2.18 | 14 s |
| `section_2_second_program_the_least_circle_and_the_complete_figures.py` | Lemma 2.4, Proposition 2.5, Definition 2.6 and Proposition 2.18 | 11 s |
| `section_2_second_program_the_switches_the_premises_and_the_middle.py` | Propositions 2.8, 2.9, 2.15, 2.16 and 2.17 | 10 s |
| `section_2_second_program_the_length_law_the_steps_and_the_figure_at_3_66.py` | Theorem 2.11, Corollary 2.12, Proposition 2.13 and Remark 2.14 | 6 s |
| `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py` | Definition 2.6, Theorem 2.7, Corollary 2.12, Propositions 2.9, 2.16 and 2.17, Proposition 9.1 and Proposition 10.4 | 9 s |
| `section_2_second_program_the_figures_at_nine_and_729_marks.py` | Proposition 2.8, Corollary 2.12 and Remark 2.14 | 80 s |
| `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py` | Theorem 2.11, Corollary 2.12, Remark 2.14 and Propositions 2.9 and 2.17 | 6 s |
| `section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py` | Lemmas 2.19 and 2.20, Theorems 2.21 and 2.22 | 41 s |
| `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py` | Lemmas 2.19 and 2.20, Theorems 2.21 and 2.22, in whole numbers with a different count | 5 s |
| `section_2_second_program_the_figure_at_nine_marks.py` | Section 2.1 and Propositions 2.9 and 2.15 | under 1 s |
| `sections_4_5_second_program_the_step_on_andersons_motive.py` | Remark 4.2 and Proposition 5.2 | 4.2 min |
| `section_5_the_rank_two_drinfeld_modules_counted_by_degree.py` | Proposition 5.2 | under 1 s |
| `section_6_the_frame_classes_and_their_axes.py` | Proposition 6.4 | under 1 s |
| `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` | Proposition 6.8 | 4 s |
| `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py` | Lemma 6.6 and Theorem 7.3 | 10 s |
| `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py` | Propositions 6.3, 6.4, 6.5 and 7.4 | 10 s |
| `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py` | Lemma 6.6, Theorems 7.3 and 7.6, and Proposition 8.3 | 9 s |
| `sections_6_to_11_the_statements_in_exact_arithmetic.py` | Propositions 6.3 and 6.4, Theorem 7.1, Corollary 7.2, Theorems 7.5 and 7.7, Proposition 8.3, Propositions 9.1, 9.4, 9.8 and 9.15, and Propositions 11.1 and 11.2 | 9 s |
| `section_7_the_whole_number_trace_on_three_pairs_of_units.py` | Theorem 7.5 | 9 s |
| `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` | Theorems 7.5 and 7.6 | 47 s |
| `section_7_second_program_theorem_7_5_at_every_level.py` | Theorem 7.5: the exhaustion of Step 6 and the second exhaustion, Steps 2 to 5 as tests on patterns of residues, every level from 3 to 2000 and level 2520 | 41 s |
| `section_7_second_program_theorem_7_6_the_closing_levels_at_every_level.py` | Theorem 7.6: the exhaustion of Step 7, the counts of Steps 5 and 6, the identities of Steps 2 and 4, every level from 3 to 2000 | 17 s |
| `section_7_second_program_the_trace_formula_on_the_step_matrices.py` | Theorem 7.1, on the step's twelve matrices, at the eleven closing levels of Theorem 7.6 and at 13 | 10 s |
| `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py` | Theorem 7.3: each step of the proof, the weights and the trace formula for the sixteen matrices of the third turns, the two counts, and the criterion for the 48 alone | 31 s |
| `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py` | Theorem 7.3, every word at the four levels for each of the sixteen matrices, by images modulo a prime | 14 s |
| `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | Proposition 6.3, Proposition 7.4, Theorem 7.7, Remark 7.8, Propositions 8.1 and 8.3, Proposition 9.3 and Lemma 9.5 | 1 s |
| `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py` | Theorem 7.7(a), Remark 7.8 and Proposition 8.3 | 13 s |
| `section_8_the_division_writes_the_walk.py` | Propositions 8.1 to 8.4 and the digital roots of Section 8 | 2 s |
| `section_8_the_division_identity_at_every_divisor_prime_to_ten.py` | Proposition 8.5 and its identity at every divisor prime to ten (Section 8) | under 1 s |
| `section_9_second_program_the_places_over_2_and_the_letters.py` | Propositions 9.1, 9.4, 9.8 and 9.9, and Propositions 11.1 and 11.2 | under 1 s |
| `section_9_second_program_the_legs_at_2_in_the_completions.py` | Propositions 9.2 and 9.3, Corollary 9.6 and Proposition 9.16 | 11 s |
| `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py` | Proposition 9.13, Theorem 7.5, Proposition 11.1(e) and Proposition 11.3 | 7 s |
| `section_9_the_letter_and_the_two_point_base_in_witt_vectors.py` | Proposition 9.15 | 3 s |
| `section_9_the_walk_at_level_7_in_no_minuscule_local_model.py` | Proposition 9.17 | under 1 s |
| `section_9_the_lifts_of_the_crossings_in_characteristic_zero.py` | Propositions 9.18, 9.19, 9.21 and 9.22 and Theorem 9.20 | 5 s |
| `section_9_second_program_the_lifts_of_9_9_and_the_minuscule_lift.py` | Propositions 9.18 and 9.24 | 41 s |
| `sections_9_10_second_program_the_minuscule_lift_and_the_partial_frobenii.py` | Propositions 9.18 and 9.24, and Propositions 10.2 and 10.4 | 5 s |
| `sections_9_to_11_second_program_the_chart_the_partial_frobenii_and_the_transposition.py` | Proposition 9.13, Propositions 10.2 and 10.4, and Proposition 11.1(e) | under 1 s |
| `section_10_the_family_over_seven_and_nine.py` | Propositions 10.1 to 10.5 and Proposition 9.3 | under 1 s |
| `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | Proposition 11.3, Remark 11.4, Corollary 7.2 and Proposition 6.3 | under 1 s |
| `front_matter_the_reference_mark_is_the_one_frobenius_fixed_mark_through_every_level.py` | Proposition O | under 1 s |
| `front_matter_the_lines_steps_and_units_are_exact.py` | the product of the chords from one mark; the chords and the two lengths of the measured figure; steps 2 to 5 of the third section of the front matter | 5 s |
| `section_11_the_chords_at_every_place.py` | Proposition 11.5 | 8 s |
| `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` | the identity of a repeated step; the remainders of one divided by N | under 1 s |
| `front_matter_the_marks_carry_the_product_formula_at_every_place.py` | the product formula at every place: the least level of Proposition 2.5 for every prime below 10,000; the chords to the polygon of p marks | 11 s |
| all 47 programs, one after another | | 14.3 min |

## Independent second programs

The paper states that every statement of Section 2, and many of Sections 4 to 11, is checked by at least two programs,
and that twenty-three of the forty-seven programs share no code with the other twenty-four. Each of the 23 programs whose names
contain `second_program` shares no code with the first programs; their docstrings state the arithmetic each uses. Where two programs check the same statement, their results agree. The
24 first programs are the others, eight of them added in versions 3, 5 and 6. The second programs:

- `section_2_second_program_the_statements_of_the_figure.py`
- `section_2_second_program_the_complete_figures_and_the_premises.py`
- `section_2_second_program_the_least_circle_and_the_complete_figures.py`
- `section_2_second_program_the_switches_the_premises_and_the_middle.py`
- `section_2_second_program_the_length_law_the_steps_and_the_figure_at_3_66.py`
- `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py`
- `section_2_second_program_the_figures_at_nine_and_729_marks.py`
- `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py`
- `section_2_second_program_the_figure_at_nine_marks.py`
- `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py`
- `sections_4_5_second_program_the_step_on_andersons_motive.py`
- `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py`
- `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`
- `section_7_second_program_theorem_7_5_at_every_level.py`
- `section_7_second_program_theorem_7_6_the_closing_levels_at_every_level.py`
- `section_7_second_program_the_trace_formula_on_the_step_matrices.py`
- `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py`
- `section_9_second_program_the_places_over_2_and_the_letters.py`
- `section_9_second_program_the_legs_at_2_in_the_completions.py`
- `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`
- `section_9_second_program_the_lifts_of_9_9_and_the_minuscule_lift.py`
- `sections_9_10_second_program_the_minuscule_lift_and_the_partial_frobenii.py`
- `sections_9_to_11_second_program_the_chart_the_partial_frobenii_and_the_transposition.py`

The ten programs added in versions 3, 5 and 6, the four of the front matter, the two of Section 2.8, the two of the proof of Theorem 7.3 and those of Propositions 6.8 and 11.5, import nothing from the thirty-seven programs of the earlier versions or from each other; apart from import lines, the only code they have in common is the lines that run their checks and print HOLDS or FAILS.

## Coverage of Section 14

Each row of the table in Section 14 of the paper, with the programs that check it.

| Statement (row of Section 14) | Programs | Coverage |
|---|---|---|
| Lemma 2.4 | `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_least_circle_and_the_complete_figures.py` | covered |
| Proposition 2.5 | `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_least_circle_and_the_complete_figures.py`, `section_2_second_program_the_complete_figures_and_the_premises.py` | covered |
| Definition 2.6 | `section_2_second_program_the_least_circle_and_the_complete_figures.py`, `section_2_second_program_the_complete_figures_and_the_premises.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py` | covered |
| Theorem 2.7 | `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py` | covered |
| Proposition 2.8 | `section_2_second_program_the_complete_figures_and_the_premises.py`, `section_2_second_program_the_switches_the_premises_and_the_middle.py`, `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_figures_at_nine_and_729_marks.py` | covered |
| Proposition 2.9 | `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py`, `section_2_second_program_the_complete_figures_and_the_premises.py`, `section_2_second_program_the_figure_at_nine_marks.py`, `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py`, `section_2_second_program_the_switches_the_premises_and_the_middle.py` | covered |
| Proposition 2.10 | `section_2_the_length_law_and_the_staircase.py`, `section_2_second_program_the_complete_figures_and_the_premises.py` | covered |
| Theorem 2.11 | `section_2_the_length_law_and_the_staircase.py`, `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_length_law_the_steps_and_the_figure_at_3_66.py`, `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py` | covered |
| Corollary 2.12 | `section_2_the_length_law_and_the_staircase.py`, `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_length_law_the_steps_and_the_figure_at_3_66.py`, `section_2_second_program_the_figures_at_nine_and_729_marks.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py`, `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py` | covered |
| Proposition 2.13 | `section_2_the_length_law_and_the_staircase.py`, `section_2_second_program_the_length_law_the_steps_and_the_figure_at_3_66.py`, `section_2_second_program_the_statements_of_the_figure.py` | covered |
| Remark 2.14 | `section_2_the_length_law_and_the_staircase.py`, `section_2_second_program_the_length_law_the_steps_and_the_figure_at_3_66.py`, `section_2_second_program_the_figures_at_nine_and_729_marks.py`, `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py` | covered |
| Propositions 2.15 and 2.16 | `section_2_second_program_the_figure_at_nine_marks.py`, `section_2_second_program_the_complete_figures_and_the_premises.py`, `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_switches_the_premises_and_the_middle.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py` | covered |
| Proposition 2.17 | `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_complete_figures_and_the_premises.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py`, `section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py`, `section_2_second_program_the_switches_the_premises_and_the_middle.py` | covered |
| Proposition 2.18 | `section_2_second_program_the_complete_figures_and_the_premises.py`, `section_2_second_program_the_least_circle_and_the_complete_figures.py` | covered |
| Lemmas 2.19 and 2.20, Theorems 2.21 and 2.22 | `section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py`, `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py` | covered |
| Remark 4.2 | `sections_4_5_second_program_the_step_on_andersons_motive.py` | covered; the Carlitz module is computed at every irreducible P of degree 1 to 6, t^2 + t + 1 among them |
| Proposition 5.2 | `section_5_the_rank_two_drinfeld_modules_counted_by_degree.py`, `sections_4_5_second_program_the_step_on_andersons_motive.py` | covered |
| Proposition 6.3 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | covered |
| Proposition 6.4 | `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py`, `section_6_the_frame_classes_and_their_axes.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py` | covered |
| Proposition 6.5 | `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | covered |
| Lemma 6.6 | `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py` | covered |
| Proposition 6.8 | `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` | covered |
| Theorem 7.1 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `section_7_second_program_the_trace_formula_on_the_step_matrices.py` | covered; the second program checks the identity for each of the sixteen elements of SU(2) over the eight third turns, and the step's twelve matrices against 4e1 - e3 modulo a prime for every triple of units and every third turn at the eleven closing levels and at 13 |
| Corollary 7.2 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | covered |
| Theorem 7.3 | `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py`, `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py`, `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py` | covered |
| Proposition 7.4 | `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py` | covered |
| Theorem 7.5 | `section_7_second_program_theorem_7_5_at_every_level.py`, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`, `section_7_the_whole_number_trace_on_three_pairs_of_units.py`, `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py`; the Lean proof in `absolute-shtuka-lean.zip` | covered at every level: the exhaustion of Step 6 over the 805,080 triples of the 42 candidate levels, in Z[zeta_N] and by images modulo a prime; the second exhaustion over 375,172,559 triples at the 132 further levels; every level from 3 to 2000 and level 2520 |
| Theorem 7.6 | `section_7_second_program_theorem_7_6_the_closing_levels_at_every_level.py`, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`, `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`; the Lean proof in `absolute-shtuka-lean.zip` | covered at every level: the exhaustion of Step 7 over 69,077, 389 and 14 words at the levels dividing 2520, 840 and 120, by images modulo a prime and in Z[zeta_N]; every level from 3 to 2000 |
| Theorem 7.7 | `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | covered; (a) in F_2[x] at the 594 pairs, see below |
| Remark 7.8 | `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | covered |
| Section 8 | `section_8_the_division_writes_the_walk.py`, `section_8_the_division_identity_at_every_divisor_prime_to_ten.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py` | covered |
| Propositions 9.1 to 9.4 | `section_9_second_program_the_places_over_2_and_the_letters.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_9_second_program_the_legs_at_2_in_the_completions.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `section_10_the_family_over_seven_and_nine.py` | covered |
| Corollary 9.6 | `section_9_second_program_the_legs_at_2_in_the_completions.py` | covered |
| Proposition 9.9 | `section_9_second_program_the_places_over_2_and_the_letters.py` | covered |
| Proposition 9.13 | `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`, `sections_9_to_11_second_program_the_chart_the_partial_frobenii_and_the_transposition.py`, `section_2_second_program_the_statements_of_the_figure.py` | covered |
| Proposition 9.15 | `section_9_the_letter_and_the_two_point_base_in_witt_vectors.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py` | covered |
| Proposition 9.17 | `section_9_the_walk_at_level_7_in_no_minuscule_local_model.py` | covered |
| Propositions 9.18 to 9.22 | `section_9_the_lifts_of_the_crossings_in_characteristic_zero.py`, `section_9_second_program_the_lifts_of_9_9_and_the_minuscule_lift.py`, `sections_9_10_second_program_the_minuscule_lift_and_the_partial_frobenii.py` | covered; the second programs check Proposition 9.18 |
| Proposition 9.24 | `section_9_second_program_the_lifts_of_9_9_and_the_minuscule_lift.py`, `sections_9_10_second_program_the_minuscule_lift_and_the_partial_frobenii.py` | covered, in two programs |
| Section 10 | `section_10_the_family_over_seven_and_nine.py`, `sections_9_10_second_program_the_minuscule_lift_and_the_partial_frobenii.py`, `sections_9_to_11_second_program_the_chart_the_partial_frobenii_and_the_transposition.py`, `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_arithmetic_of_the_figures_in_exact_integers.py` | covered |
| Section 11 | `section_11_the_chords_at_every_place.py` (Proposition 11.5), `section_11_the_ring_of_nine_and_the_levels_with_six_units.py`, `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`, `sections_9_to_11_second_program_the_chart_the_partial_frobenii_and_the_transposition.py`, `section_9_second_program_the_places_over_2_and_the_letters.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py` | covered |
| Front matter | `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` (the identity of a repeated step), `front_matter_the_reference_mark_is_the_one_frobenius_fixed_mark_through_every_level.py` (Proposition O, to level 600), `front_matter_the_lines_steps_and_units_are_exact.py` (the product of the chords from one mark; the chords and their two lengths; steps 2 to 5), `front_matter_the_marks_carry_the_product_formula_at_every_place.py` (the product formula at every place) | covered; step 3 and the ratio of the two lengths in part in floating point |

## How the computations of Section 7 are made exact

- **Theorem 7.3.** `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py` checks each step of the proof: the 64 weights of Step 1 from the matrix entries and the trace formula as an identity of Laurent polynomials in six variables, for each of the sixteen matrices; the sum of Step 2 against the trace, term by term, as sums of powers of eta with Gaussian integer coefficients, for every tuple at the four levels and each matrix; and each part of Steps 3 and 4 on every tuple it treats, in integers modulo 7 and 9. `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py` decides every word at the four levels for each of the sixteen matrices without the proof, by the images of T at every unit of L = lcm(2N, 4) modulo a prime l = 1 (mod 252) below 2^30, with numpy int64 arithmetic; the criterion of the program for Theorem 7.5 below, applied to T^2 - D with D the common image, gives both verdicts exactly.
- **Theorems 7.5 and 7.6 at every level.** `section_7_second_program_theorem_7_5_at_every_level.py` makes the exhaustion of Step 6 of the proof of Theorem 7.5 and the second exhaustion, by two methods: whole-number coordinates modulo Phi_N, and images under zeta -> g^u modulo a prime l = 1 (mod N) above 2^30. Its docstring states and proves the criterion by which a sum of roots of unity with whole weights of absolute sum below l is decided by its images modulo l, on which Section 14 relies. `section_7_second_program_theorem_7_6_the_closing_levels_at_every_level.py` makes the exhaustion of Step 7 of the proof of Theorem 7.6 by the same two kinds of method. Both programs also test the case analyses of the proofs on every pattern of residues up to a bound, and decide every word at every level from 3 to 2000 without them.
- **Theorems 7.5 and 7.6, the sweep to level 2000.** `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` takes every level N from 3 to 2000, and N = 2520, and every word with complement halves up to multiplication of its momenta by a unit. A unit u acts on 8 tr V = 4e1 - e3 through the automorphism zeta -> zeta^u, so a value is rational on a whole orbit or on none of it, and every orbit has a member whose first pair is {1, -1}. This gives 142,025,750 triples of three distinct pairs and 143,240,338 words with repeats allowed at the levels from 3 to 2000, and the 41,041 triples at 2520. For each word the program compares the value, and kappa, with their images under a set of generators of the units, after mapping Z[zeta_N] onto the field of l elements, with l a prime, l = 1 (mod N), 2^30 < l < 2^31, and zeta_N sent to an element of order N. A difference there proves the value irrational; every word whose images agree is decided in Z[x]/(Phi_N). In the run reported here no word whose images agreed was irrational, so this second step decided only the closing words. `section_7_the_whole_number_trace_on_three_pairs_of_units.py` computes the 805,080 triples over the 42 candidate levels, and every triple at every level from 3 to 200, directly in Z[x]/(Phi_N); the two methods agree on the levels to 200.
- **Theorem 7.7(a).** `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py` computes Phi_n(-1) as an exact integer for every n to 400. At each of the 594 pairs (N, b), with starting unit 1, it reduces the product e3 of the three periods in F_2[x]/(Phi_N) and finds a unit; it also computes 8 tr V for each of the eight third turns in Z[zeta_L], L = lcm(2N, 4), finds it equal to 4e1 - e3, and finds its reduction a unit in F_2[x]/(Phi_L). A starting unit a gives the image of the same value under zeta -> zeta^a, which permutes the places over 2.

## The Lean sources of Theorems 7.5 and 7.6

- `absolute-shtuka-lean.zip`, deposited with the record: the Lean 4 sources (Lean 4.34.0-rc2, Mathlib revision
  c4a007f4389f67c1f224c4b87984a3470754b53f) of the level statements of Theorems 7.5 and 7.6 at every level, on the
  axioms propext, Classical.choice and Quot.sound alone, with the script that rebuilds and checks them, the record of
  that check, and a README that names what is proved and what rests on the programs above.

## Floating-point checks

Every statement in the coverage table has an exact check in the package. The following checks are also made in
floating point, with the tolerances given; each entry names the programs that check the same statement exactly.

- Proposition 2.15: the position of the middle crossing, 1/(2 cos 20 degrees) of the radius (`section_2_second_program_the_figure_at_nine_marks.py`, `section_2_second_program_the_statements_of_the_figure.py`, `section_2_second_program_the_switches_the_premises_and_the_middle.py`); its exact value is checked in `section_2_second_program_the_complete_figures_and_the_premises.py`.
- Proposition 6.4: the axes of the 24 rotations of the cube are classified in floating point at 1e-9 in `section_6_the_frame_classes_and_their_axes.py`; `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py` checks the statement with the frames as signed permutation matrices in integer arithmetic.
- Theorem 7.5 and Section 8: floating-point screens over all embeddings, at 1e-7 to level 300 (`section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`) and at 1e-9 for every N and b to 200 (`section_8_the_division_writes_the_walk.py`). Exact: `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` at every level to 2000 and at 2520, and `section_7_the_whole_number_trace_on_three_pairs_of_units.py`. The six-letter divisions with complement halves are among the words `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` decides, since their momenta a, ab, ab^2 lie on three distinct pairs.
- Theorem 7.6: kappa = 175 at level 28 and 3 at level 36, at 1e-9 with invariance under every unit (`sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`). Exact: `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`.
- Theorem 7.7(a): the values Phi_n(-1), formed as products of complex numbers and checked to be odd whole numbers at 1e-6 (`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`). Exact: `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`.
- Remark 7.8: 8 tr V for the five frame classes at levels 7, 9, 14 and 18 and both generators, whole within 1e-9 (`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`). Exact: `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`.
- Proposition 8.3: the two values at level 13, (-7 +- 5 sqrt 13)/2, with sum -7 and product -69, at 1e-9 (`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`) and to six decimals (`sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`). Exact: `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`; the levels themselves are found in exact arithmetic (`sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_8_the_division_writes_the_walk.py`).
- Step 3 of the front matter: no rate p/q in lowest terms with q from 2 to 36 returns at a full turn, every such phase lying more than 0.17 from 1; the cube root of unity of the rate 1/3 lies more than 1 from 1; the nine ninth roots of unity lie more than 0.68 apart (`front_matter_the_lines_steps_and_units_are_exact.py`). Exact, in the same program: the whole rates from -4 to 4 return, the rate 1/2 gives -1, and the ninth power of each ninth root is 1.
- The product formula in the front matter: the eight chords from one mark on nine marks multiply to 9 within 1e-12 (`front_matter_the_lines_steps_and_units_are_exact.py`). Exact, in the same program: the product of 1 - zeta^k over k = 1, ..., N - 1 is N in Z[zeta_N] for every N from 2 to 60.
- The product formula at every place: the p - 1 chords to the polygon of p marks multiply to p within 1e-40 for every prime below 60 (`front_matter_the_marks_carry_the_product_formula_at_every_place.py`). Exact, in the same program: the product reduced modulo Phi_N is p for every prime p below 60 and every level N up to 200 of Proposition 2.5 that p divides.
- The two lengths of the measured figure's lines: their ratio equals 1 + 2cos(4 pi/9) within 1e-14 (`front_matter_the_lines_steps_and_units_are_exact.py`). Exact, in the same program: the ratio has degree 3, and the two lengths against the radius have degrees 2 and 6.

## AI assistance

These programs were developed with AI assistance (Anthropic's Claude). Every assertion is machine-checked, and the
author holds sole responsibility for all claims.

## License

MIT; see `LICENSE`.
