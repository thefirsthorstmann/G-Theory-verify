# Programs for "The Absolute Shtuka on Discrete Terms"

Christian Horstmann, *The Absolute Shtuka on Discrete Terms: A candidate object through the division of one by seven,
with two legs at level seven and one at level nine* (2026), version 9. doi:10.5281/zenodo.25717472. ORCID 0009-0006-8623-9937.

These programs check the finite statements of the paper, in the order of its Section 15 (Verification), and make the
computations of its Appendix A, which proves Theorem 7.9. Each program opens with a docstring, or for a C file a comment,
that names the statements it checks, by the paper's numbering, and states what it computes and in which arithmetic. Where
a program prints a label from an earlier numbering of the statements, or writes the step V of the paper as U, its
docstring gives the correspondence. The programs written for version 1 cite its identifier, doi:10.5281/zenodo.25237676, and two of them, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` and `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, name Theorem 7.6 by its label in version 1, Remark 7.6. The two programs added in version 3, whose names begin with `front_matter_`, check the front matter, the three sections added in version 3, one before the Overview and two after it; they cite the identifier of all versions, doi:10.5281/zenodo.25237675. The two programs added in version 5, `section_11_the_chords_at_every_place.py` for Proposition 11.5 and `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` for the statement on the identity of a repeated step in the logical definition, cite the same identifier. The six programs added in version 6, `section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py` and `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py` for Lemmas 2.19 and 2.20 and Theorems 2.21 and 2.22, `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` for Proposition 6.8 and `front_matter_the_marks_carry_the_product_formula_at_every_place.py` for the statement on the product formula in the logical definition, and `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py` and `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py` for the proof of Theorem 7.3, cite it too. The 94 files added in version 7 cite doi:10.5281/zenodo.25584453:
thirteen programs of Sections 10 and 11, for Proposition 10.6, Remark 10.7 and Proposition 11.6, and the programs,
helper modules and kernels of Appendix A, Sections A.2 to A.5.
The 169 files added in version 8 check the statements added in version 8: Section 2.9 (Lemma 2.23 to Proposition 2.31,
with Theorems 2.27 and 2.27′, and the paragraphs on V on twenty-five marks), the propositions added to Section 9
(Propositions 9.18′, 9.18″, 9.25 to 9.41, 9.44 and 9.51 to 9.54, Lemma 9.56 and Proposition 9.57), which subsection 13.3
cites, subsections 13.1, 13.2 and 13.4, Section 14.4, and Proposition 14.6 in Section 14.7. Their docstrings name the
statements they check by the paper's numbering and cite no identifier. Some docstrings and printed lines also use labels
of the notes from which the programs were written; the section Working labels in the recorded outputs gives the
statements of the paper to which they correspond.

The 198 program files added in version 9 check the statements added in version 9: Section 2.9 (Proposition 2.31 on
eighteen marks, the weight of a crossed switch), Proposition 9.17a, the census after Proposition 10.4, Proposition 11.9,
Sections 13.1, 13.2 and 13.4, Sections 13.5, 13.6, 13.7 and 13.9 to 13.12, Definition 14.4a to Corollary 14.4e and
Definition 14.4g to Remark 14.4l in Section 14.4, and Section 14.8. They are 175 programs, 21 helper modules, one kernel in C and one shell script, listed
under Programs added in version 9. Three of the programs stand in the folder
`the_two_orientations_the_leg_one_and_the_scalar_multiples/`, named for what they check.
Each program's docstring names the statements it checks by the paper's numbering, or by the labels given in the section
Working labels of the files added in version 9.

The folder holds 509 program files: 448 programs that are run on their own, 434 in Python and 14 in C; 46 helper
modules, which programs import; 14 C kernels, which programs run; and one shell script, the commands of the 148 parts of
an enumeration. Twelve of the helper modules can also be run on their own: the two of version 7, two of version 9, which
test their arithmetic, and eight of version 8,
three that check the candidates for P5 on the family of settings, the no-uncrossing property on nine to eighteen marks
and the residual cases at the levels 60 and 20, one that prints the orbits of the closing two-axis words at the odd
levels under the symmetries of the tails, the three helper modules of Section 14.4, which run their own tests, and the
helper module of the records of the search runs, which merges the run folders named on its command line. It also holds
the folder `data/`, with the files that programs read, and the folder
`outputs/`, with the outputs of the runs reported below.

## Requirements

- Python 3. The runs reported below used Python 3.9.6.
- sympy (1.14.0) and numpy (2.0.2); scipy (1.13.1) for
  `section_2_second_program_the_figures_at_nine_and_729_marks.py`; mpmath (1.3.0, installed with sympy) for
  `section_2_second_program_the_switches_the_premises_and_the_middle.py`,
  `front_matter_the_marks_carry_the_product_formula_at_every_place.py` and
  `appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py`.
- A C compiler with POSIX threads, for the 24 C files of Appendix A; the four C files of version 9 use no threads. The runs reported below used Apple clang 17.0.0 on
  macOS (x86_64).
- pytest (8.4.2), optional: the ten programs of version 6 that define tests, the four of the front matter, the two of
  Section 2.8, the two of the proof of Theorem 7.3, `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py`
  and `section_11_the_chords_at_every_place.py`, also run under pytest.

```
python3 -m pip install sympy numpy scipy
```

Each C file gives its compile line in its opening comment. One line compiles all of them, from this folder, each binary
taking the name of its source without `.c`, which is the name under which the programs run it:

```
for f in *.c; do cc -O2 -o "${f%.c}" "$f" -lm -lpthread; done
```

`appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py`
compiles its kernel itself when the binary is absent; the other programs expect their kernels compiled. With `-Wall`
added, three files give one warning each, none of which affects a result: an empty loop body in the argument parsing of
`appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate.c` (the search for the
separator `--`), which is reported without `-Wall` too, and an unused function in
`appendix_a_3_the_lifts_of_the_bad_tuples_kernel.c` and in `appendix_a_5_the_odd_triples_kernel.c`.

## The folders data/, work/ and outputs/

The programs of versions 1 to 6 read no files and write none. `walk_library_zeta28_and_frames.py` is a helper module,
imported by `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`; it must lie in the same folder and is not
run on its own. Random samples use fixed seeds, except in one check of
`sections_6_to_11_the_statements_in_exact_arithmetic.py`, an identity that holds for every pair and whose printed output
does not depend on the sample.

The programs added in version 7 find their kernels, helper modules and data through the folder that holds them, and are
run from this folder. `data/` holds the files they read, copied byte for byte from the runs that made them:

- `appendix_a_2_first_program_results/`: the result files of
  `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` at every
  level from 3 to 120 and at the nine further levels 124, 128, 148, 164, 172, 188, 212, 236 and 244, which the second
  programs of Proposition A.2.1 and the helper module
  `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` read. `levels_3_to_84/`
  holds the same files for the levels from 3 to 84, which `appendix_a_5_second_program_the_twenty_levels.py` reads for
  its controls.
- `appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/`: the closing six-tuples at the seventeen levels of
  Theorem 7.9 and their hash tables, as
  `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` writes them when it is
  run, which the programs of the case-(c) lifts and of Table A.3 read. `closing_words/` holds the same seventeen lists
  of closing six-tuples, which programs of Appendix A.5 read.
- `appendix_a_3_closing_six_tuples_by_a_meet_in_the_middle_enumeration/`,
  `appendix_a_3_closing_six_tuples_by_an_exact_matrix_library/` and `appendix_a_3_the_bad_tuples_modulo_p/`: the stored
  lists that `appendix_a_3_the_lifts_of_the_bad_tuples.py` reads.
- `orbits_for_the_component_pairs_kernel/`, `orbits_for_the_full_binary_table/` and `orbits_for_the_pair_49_81/`: the
  orbit representatives that `appendix_a_5_second_program_the_component_pairs_kernel.c`,
  `appendix_a_5_second_program_the_full_binary_table.c` and
  `appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side.c` read.
- the recorded outputs of fourteen programs of Appendix A.5 (`appendix_a_5_*.out.txt` and `the_coarse_binary_condition_table.out.txt`), with the controls of a run of `appendix_a_5_every_word_at_listed_levels.py` at 540 that was stopped before the level was done, which the two programs of Theorem A.5.7 and several programs of Proposition A.5.5 read; and five lists of levels: `remaining_levels_by_cost.txt`, the 1,212 levels left after the pair sieve of Proposition A.5.5(i), with their costs, cheapest first, which several programs read; `excluded_by_binary_and_125_L.txt`, `excluded_by_full_binary_L.txt` and `excluded_by_triple_join_L.txt`, the recorded copies of the lists that the coarse binary table, the full binary table and the triple join write to `work/`; and `remaining_after_every_exclusion_U.txt`, which is empty.

The 1,132 files of `data/`, the 347 of version 7, the 335 added in version 8 and the 450 added in version 9, are listed with their sha256 in
`data/SHA256SUMS.txt`; from `data/`, the command `shasum -a 256 -c SHA256SUMS.txt` (or `sha256sum -c SHA256SUMS.txt`)
checks them. Some contents occur under more than one name: 111 contents, whose further copies take 3,262,793 bytes. In
the data of version 7 a content occurs under two or three names because programs read it under each name; among the
closing sets of version 8, the four tails have one closing set at the level 3, and nine closing sets are empty. The
files of equal content are:

- `data/levels_3_to_84/level_NNN.json` and `data/appendix_a_2_first_program_results/level_NNN.json`, for each of the 82
  levels from 3 to 84;
- `data/closing_words/closing_words_at_NNN.txt` and
  `data/appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/closing_words_at_NNN.txt`, for each of the
  seventeen levels of Theorem 7.9;
- `data/appendix_a_3_closing_six_tuples_by_a_meet_in_the_middle_enumeration/closing_tuples_at_level_NNN.txt` and
  `data/appendix_a_3_closing_six_tuples_by_an_exact_matrix_library/closing_tuples_at_level_NNN.txt`, for the levels 7, 9,
  12, 20 and 28, where the two methods of enumeration give the same list;
- `data/appendix_a_3_the_bad_tuples_modulo_p/bad_mod_3.txt`,
  `data/orbits_for_the_component_pairs_kernel/reps_O_3_1_U.txt` and `data/orbits_for_the_full_binary_table/reps_3.txt`;
- `data/orbits_for_the_component_pairs_kernel/reps_O_3_2_U.txt` and `data/orbits_for_the_full_binary_table/reps_9.txt`;
- `data/orbits_for_the_component_pairs_kernel/reps_O_3_4_U.txt`, `data/orbits_for_the_pair_49_81/reps_81_chi0.txt` and
  `data/orbits_for_the_pair_49_81/reps_81_chi1.txt`;
- `data/orbits_for_the_component_pairs_kernel/reps_O_5_1_U.txt` and `data/orbits_for_the_full_binary_table/reps_5.txt`;
- `data/orbits_for_the_component_pairs_kernel/reps_O_7_1_U.txt` and `data/orbits_for_the_full_binary_table/reps_7.txt`;
- `data/orbits_for_the_component_pairs_kernel/reps_O_5_3_U.txt`, `data/remaining_after_every_exclusion_U.txt` and nine
  files of `data/section_13_4_the_closing_two_axis_words_at_the_odd_levels/`, `C_Ga_5.txt`, `C_Ga_13.txt`,
  `C_Ga_17.txt`, `C_Gb_5.txt`, `C_Gb_13.txt`, `C_Gb_17.txt`, `C_Gc_11.txt`, `C_Gc_17.txt` and `C_I_11.txt`, all empty;
- `C_Ga_3.txt`, `C_Gb_3.txt`, `C_Gc_3.txt` and `C_I_3.txt` in
  `data/section_13_4_the_closing_two_axis_words_at_the_odd_levels/`, the closing set at the level 3 of each of the four
  tails.

Work files go to `work/` in this folder; each program that writes there creates it when it is missing. Among them,
`appendix_a_3_second_program_the_case_c_lifts.py` writes its files of candidates there and removes them when no pair is
accepted, and `appendix_a_4_the_prime_power_cases_flags_retested.py` and
`appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py` write there the lifts that pass
(`prime_power_passing_*.txt`), which they read back. A program that reads a file written there by another program says so
in its docstring ("Run it after ..."), and the commands below are in an order that respects this. No program of versions 1 to 8 writes into
`data/`. Some programs of Appendices A.2 to A.4 write elsewhere, as their docstrings state:

- `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` writes
  `level_NNN.json` into the folder named on its command line, which must exist;
  `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py`, run on its own, writes
  into the folder named on its command line, which it creates;
  `appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py` writes the file named on its command line; the C
  programs write the files named on their command lines.
- `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py`
  keeps the progress file of its kernel in `work_appendix_a_2_second_program/` and removes it when a level is done.
- `appendix_a_3_the_lifts_of_the_bad_tuples.py` writes its outputs, lists and representatives beside itself, under names
  that begin with `appendix_a_3_lifts_`. `appendix_a_4_the_case_c_lifts_by_17_and_19.py` writes the input and output
  files of its kernel beside itself and removes them.

`outputs/` holds the output of each run of a program added in version 7 from which its runtime in the tables below is
taken, named after the program with `.out.txt` in place of its extension; a program run in parts has one file for each
part. For a long program it is the output of the configuration run here. The three programs of Table A.3 that drive the
kernel of the column Q and the prime-power kernels have no output there; the outputs of their kernels, run alone, are
there.

Thirteen outputs name, in the command lines they record, the short script or the file of levels with which the run was
made; the scripts ran a configuration of a program of this folder, through its own functions or with the commands its
comment gives, and are not part of the folder. Each corresponds to a program as follows:

| Output | Script or file named in it | What was run |
|---|---|---|
| `outputs/appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.parts.out.txt` | `run_part1_primes_5_to_71.sh`, `run_part2_primes_73_to_211.sh`, `run_part3_prime_powers.sh`, `run_part4_squares_lift.sh` | `appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c`, compiled, in the modes its comment describes, in four parts: the primes from 5 to 71, the primes from 73 to 211, the prime powers, and the six squares from 169 to 961 by lifting |
| `outputs/appendix_a_5_every_word_at_143_and_182.out.txt` | `checks/smoke/smoke_37_every_word_at_the_controls_and_182.py` | `appendix_a_5_every_word_at_143_and_182.py`: the loop of its main() over the controls 36, 52 and 84 and the level 182 |
| `outputs/appendix_a_5_every_word_at_540_660_780_and_1260.out.txt` | `checks/smoke/smoke_64_every_word_m2_below_half_controls_and_126.py` | `appendix_a_5_every_word_at_540_660_780_and_1260.py`: its main() with the level 126 in place of the four levels, so that the controls 36, 52 and 84 and one level run |
| `outputs/appendix_a_5_every_word_at_listed_levels.out.txt` | `checks/smoke/levels_126.txt`, `checks/smoke/levels_300.txt` | `appendix_a_5_every_word_at_listed_levels.py` at the level 126 and at the level 300; each file holds one level |
| `outputs/appendix_a_5_second_program_the_full_binary_table.out.txt` | `checks/run_the_full_binary_table.sh` | `appendix_a_5_second_program_the_full_binary_table.c`, compiled, with the commands its comment lists: the whole table |
| `outputs/appendix_a_5_second_program_the_twenty_levels.out.txt` | `checks/smoke/smoke_66_the_twenty_levels_controls_and_150.py` | `appendix_a_5_second_program_the_twenty_levels.py`: its main() with the level 150 in place of the twenty levels, so that every control from 3 to 84 and one level run |
| `outputs/appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.out.txt` | `checks/smoke/smoke_41_the_controls_and_the_level_125.py` | `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py`: its controls (1) and (2) and its part at 125 |
| `outputs/appendix_a_5_the_component_pair_sieve.out.txt` | `checks/smoke/smoke_39_the_component_pair_sieve_at_four_small_pairs.py` | `appendix_a_5_the_component_pair_sieve.py`: its main() with its table of pairs cut to (3, 5), (3, 7), (5, 7) and (7, 11) |
| `outputs/appendix_a_5_the_full_binary_condition_table.out.txt` | `checks/smoke/smoke_44_control_2_and_the_components_3_and_5.py` | `appendix_a_5_the_full_binary_condition_table.py`: its control (2), the representatives and candidate lists for a = 0 to 6, and the table at the components 3 and 5 |
| `outputs/appendix_a_5_the_odd_triple_5_7_9.out.txt` | `checks/smoke/smoke_57_the_odd_triple_5_7_9_parts_a3_and_b.py` | `appendix_a_5_the_odd_triple_5_7_9.py`: its parts A3 and B |
| `outputs/appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.out.txt` | `checks/smoke/smoke_58_the_odd_triples_control.py` | `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py`: the control of its main() |
| `outputs/appendix_a_5_the_triple_join.out.txt` | `checks/smoke/smoke_49_the_triple_join_controls_and_a_at_most_1.py` | `appendix_a_5_the_triple_join.py`: its controls (1) and (2) and the pairs (5, 11) and (7, 11) at a = 0 |
| `outputs/appendix_a_5_three_odd_components_at_a_2.out.txt` | `checks/smoke/smoke_55_three_odd_components_one_combination.py` | `appendix_a_5_three_odd_components_at_a_2.py`: the check of the 150 survivors at (11, 7) and the triple (3, 7, 11) for one of the sixteen choices of characters |

Five files carry the times, in UTC, at which their runs started or finished:
`outputs/appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.parts.out.txt`,
`outputs/appendix_a_3_the_lifts_of_the_bad_tuples.out.txt`,
`outputs/appendix_a_5_every_word_at_540_660_780_and_1260.out.txt`,
`outputs/appendix_a_5_second_program_the_twenty_levels.out.txt` and
`data/appendix_a_5_every_word_at_540_660_780_and_1260.out.txt`.

Three outputs of version 7 were made again on 25 December 2026, from a copy of this folder, with the commands they
record, and replace the files of version 7. In
`outputs/appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.out.txt`
and `outputs/appendix_a_5_second_program_the_twenty_levels.out.txt` the line that names the sha256 of the source of the
kernel, `appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field.c`, gave its value
before an edit of that file (27612a8c32d90a098dc4c3c6ed38195b3e5019beaa56a0d24df26655e86c5335 and
0c2cdec6303a6ffdfe82c718311b745a7380c519335f9136133ab4899a64c944); in this folder it is
49d40cff5ac0e0b72f859769d3d6e7542de79bc670bd21d3cd815f66c0dd8fe7, which the new runs print.
`outputs/appendix_a_4_the_lifts_that_satisfy_q_kernel.out.txt` kept only the line of counts of each of its nine
configurations. Apart from the kernel's sha256, the lines of the lifts that pass, the times and the dates, each new
output agrees line by line with the file it replaces. The kernel of the column Q prints, at each configuration, up to 20
lifts that pass, the first that its four threads report, so these lines can change from run to run: in two further runs
of the nine configurations they were the same, in the same order, at 3 2 4 and 3 4 4, and differed in content or order
at each of the other seven in at least one run, while the line of counts was the same in every run. The runtimes in the
tables below for these three commands are those of the new runs.

The programs added in version 8 find their helper modules and data through the folder that holds them, and are run from
this folder; they write no files in this folder. Some read a file of this folder by path instead of importing it: five
programs of subsection 13.2 read the program of Proposition 13.2.3 and run its part before the loop V5, and one of them,
`section_13_2_proposition_13_2_10_the_two_stable_lines_of_proposition_9_18_prime_split_the_walks_lattice.py`, also runs
the block of the program of Proposition 13.2.10 on the walk's lattice that builds its local models;
`section_2_9_proposition_2_29_the_item_on_s_on_nine_marks_under_two_readings_of_p6.py` reads the output of
`section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py` in `outputs/`, and that program's
source, to find which reading of P6 it used; five programs, four of Section 2.9 and one of Section 14.4, import the
battery of Section 14.4 by path; the battery checks the sha256 of its first helper module against
`data/section_14_4_the_recorded_hashes_of_the_modules_imported_by_path.txt` before importing it, and that module does
the same for the second, which imports the third by path. `section_13_1_coefficients_counts_gluings_and_density.py`
loads the functions box, twists, commute and swap of `section_13_1_commuting_partial_twists_bounded_by_two_alpha.py`
from its file, and `section_13_4_necessity_at_28_44_52_and_68_the_decision_tables_transcribed.py` reads the recorded
outputs of the four written-proof programs of the necessity at 28, 44, 52 and 68 in `outputs/` of the folder named on
its command line. `section_13_1_the_third_case_over_f2_with_omega_a_coboundary.py` imports
`section_13_1_the_third_case_at_the_first_order_one_modulo_a_large_prime_and_over_f2.py` as a module and uses its
functions.
`section_13_4_theorem_13_4_1_the_representatives_at_36_60_84_and_the_candidates_at_84_by_orbits_negative_controls.py`
reads the program of Theorem 13.4.1 from its file, writes three changed copies of it in a temporary folder of the
system, runs each, and removes the folder. The programs of Propositions 13.2.67 and 13.2.69 read the extractions of the
texts they cite in a folder named `sources` beside this folder, when it is there (section How to run).
`section_13_1_the_idempotents_are_integral_at_2.py` reads
`section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py` from its
file and executes its lines 1 to 285, its definitions, with their printing silenced.
`section_13_1_the_third_case_over_f2_the_first_order_coefficient_of_the_determinant_for_any_omega.py` imports
`section_13_1_library_matrices_and_polynomials_over_f2_for_the_third_case.py` as a module. The files added to `data/` in
version 8:

- `section_2_9_the_records_of_the_searches/`: the records of the 25 runs of the C search of Lemma 2.23 (folders
  `v3_*`, 293 files), copied byte for byte; the search itself, a program in C in its third version, is not part of the
  folder. The two programs of Lemma 2.23 read them through
  `section_2_9_library_the_merged_records_of_the_searches.py`, which, run on its own, merges the run folders named on
  its command line.
- `section_13_4_the_closing_two_axis_words_at_the_odd_levels/`: the closing two-axis words at the odd levels from 3 to
  21, one file for each tail and level (36 files), written by an enumeration that is not part of the folder; nine
  programs and two runnable helper modules of subsection 13.4 read them.
- `section_13_4_the_decisions_at_the_representative_placements_at_28_44_52_and_68.txt`: the recorded decisions at the
  representative placements at the levels 28, 44, 52 and 68, which the program of Rules 13.4.10 to 13.4.13 reads.
- `section_14_4_the_notes_that_the_twelfth_test_reads/`: the four notes whose statements the twelfth test of the battery
  of Section 14.4 finds in place; the helper modules of Section 14.4 that check the premise ledger and the crossings of
  the line read two of them.
- `section_14_4_the_recorded_hashes_of_the_modules_imported_by_path.txt`: the sha256 of the two helper modules of
  Section 14.4 that are checked before they are imported, as they stand in this folder.

Eight programs of subsection 13.4 also read `data/closing_words/` of version 7.

The files added to `data/` in version 9:

- `section_2_9_the_148_parts_on_eighteen_marks/`: the 148 outputs of the enumeration of Proposition 2.31 on eighteen marks,
  which the program that merges them reads.
- `section_2_9_proposition_2_31_second_program_the_200_parts_on_eighteen_marks/`: the 200 outputs of the same enumeration by
  the second program.
- `section_13_4_the_closing_pairs_at_the_levels_20_28_44_52_and_68.txt` and
  `section_13_4_the_closing_pairs_at_the_levels_36_60_and_84.txt`: the closing pairs at these levels, which programs of
  Section 13.4 write and others read.
- `section_14_8_the_lines_on_eighteen_marks_by_parts/` (91 files) and
  `section_14_8_the_lines_on_fifteen_marks_from_mark_1.raw.out.txt`: the lines that the readings of the graph beyond nine
  marks use.
- `section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.raw.out.txt`,
  `section_14_8_the_most_faces_with_one_segment_removed.raw.out.txt` and
  `section_14_8_the_sixty_drawings_for_the_most_faces.input.txt`: the outputs of the two C programs of Section 14.8 and the
  input of the second.
- `section_14_8_the_torus_drawings.json`: the torus drawings on which the open stroke crosses at no mark, with the two
  figures of Section 14.8.4 drawn from them, each as `.svg` and `.preview.png`.

`outputs/` also holds the output of each run of a program added in version 8, and of each helper module of version 8
that can be run on its own, from which its runtime in the tables below is taken, named in the same way and ending with
the lines real, user, sys and exit.

## How to run

One program:

```
python3 section_2_the_length_law_and_the_staircase.py
```

Sections 2 to 14 and the front matter, every program from this folder, each output kept beside its program and the exit
status printed:

```
SKIP="section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py section_13_11_the_hermitian_form_where_the_leg_moves_the_level_points_the_four_equations_and_two_examples.py section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py section_13_1_over_f2_the_pairs_with_legs_not_separated_the_fixed_vectors_of_degree_two_in_a_box.py section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py section_13_4_proposition_13_4_45_the_module_of_relations_at_given_primes.py section_13_4_proposition_13_4_45_the_module_of_relations_at_the_odd_primes_in_a_range.py section_13_4_propositions_13_4_45b_and_13_4_45e_the_part_of_the_module_of_relations_at_the_small_primes.py section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.py section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_from_the_matrices.py section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_with_a_fast_exact_stage.py section_13_4_the_octave_product_second_program_the_pairs_at_17_31_33_63_and_65_by_parity_classes_and_squaring.py section_13_4_the_octave_product_the_closing_pairs_at_the_five_primes_by_conjugates_with_tail_and_branch.py section_13_4_the_octave_product_the_levels_36_60_and_84_every_pair_on_unit_classes_at_9_15_and_21.py section_13_4_the_octave_product_the_words_at_36_60_and_84_from_the_matrices_screened_and_decided_exactly.py section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle.py section_14_8_the_parts_read_from_the_graph_a_torus_premise_and_one_segment_removed.py section_13_2_the_twisted_period_the_identities_of_the_text_first_version.py section_13_1_on_o_plus_o1_the_fixed_vector_of_degree_two_over_q.py section_14_4_the_systems_of_weights_that_write_the_count_weights_to_40.py"
for f in section_*.py sections_*.py front_matter_*.py; do case "$f" in *_library_*|*_transcribed.py) continue;; esac; case " $SKIP " in *" $f "*) continue;; esac; python3 "$f" > "${f%.py}.out" 2>&1; echo "$? $f"; done
python3 section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py --true-lift
python3 the_chords_of_the_regular_nine_mark_circle_are_pairwise_incommensurable.py
python3 section_13_1_commuting_partial_twists_bounded_by_two_alpha.py --search
python3 section_13_4_necessity_at_28_44_52_and_68_the_decision_tables_transcribed.py .
python3 section_13_1_the_third_case_at_the_first_order_one_modulo_a_large_prime_and_over_f2.py F2
```

The second line runs the program of Proposition 11.6 at the four levels with the map of the paper; see the next section.
The third runs the program of Proposition 14.6, whose name, as the paper cites it, has no section prefix, so that the
loop does not reach it.
The fourth runs the program of Lemma 13.1.22 to Corollary 13.1.25 with the option --search, which adds the searches over
F_2 of its Sections 11 and 12 that the paper cites; its output in `outputs/` is of that run, and the loop runs the
program without the option.
The fifth runs the program that transcribes the tables deciding the levels 28, 44, 52 and 68 into the paper's symbols.
It takes as its argument the folder whose `outputs/` holds the recorded outputs of the four written-proof programs, here
this folder, reads them, and prints the sha256 of each; the loop skips it.
The sixth runs the program of the third case of the line at the first order one with the argument F2, over F_2; the loop
runs it without the argument, over Q modulo the prime 2147483629, and its output in `outputs/` holds both runs, the run
without the argument first.
Every output is the same from run to run apart from the times printed and from part A of the programs of Propositions
13.2.67 and 13.2.69, described below. With sympy 1.13 or later, `sections_6_to_11_the_statements_in_exact_arithmetic.py`
and five programs of Sections 10 and 11,
`section_10_second_program_the_move_of_each_lattice_computed_directly_modulo_pi.py`,
`section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py`,
`section_11_the_frobenius_lift_at_the_ramified_prime_and_the_units_of_the_torsion_extension.py`,
`section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py` and
`section_11_second_program_the_first_polynomial_by_split_primes_and_the_form_of_d_at_7_14_and_18.py`, print a
SymPyDeprecationWarning (ordered comparisons with modular integers) on stderr; it is raised inside sympy's factorization
and polynomial routines and does not affect the results.

The loop skips the helper modules of version 8, whose names contain `_library_`; the eight of them that can be run on
their own are run by name, the one that merges the records of the search runs with the 25 run folders as its arguments:

```
python3 section_2_9_library_the_merged_records_of_the_searches.py data/section_2_9_the_records_of_the_searches/v3_*
python3 section_2_9_library_the_candidates_on_the_family_of_settings.py
python3 section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py
python3 section_13_4_library_the_orbits_of_the_closing_two_axis_words.py
python3 section_13_4_library_necessity_at_60_and_20_the_residual_check.py
python3 section_14_4_library_the_crossings_of_the_line_stated_as_a_description.py
python3 section_14_4_library_the_premise_ledger_and_its_count.py
python3 section_14_4_library_the_closure_and_the_requirements_of_the_logical_definition.py
```

Eight programs of version 8, `section_13_1_proposition_13_1_2_the_figure_and_its_operations.py`,
`section_13_1_proposition_13_1_2_the_twist_at_seven_nine_and_sixty_three.py`,
`section_13_1_proposition_13_1_3_and_theorem_13_1_4_the_twist_on_seven_tensor_seven.py`,
`section_13_1_corollary_13_1_5_the_one_sided_unfoldings_and_the_letter_five.py`,
`section_13_1_proposition_13_1_6_the_ghost_components_of_the_witt_space_and_where_they_meet.py`,
`section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py`,
`section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py` and
`section_13_4_theorem_13_4_33_second_program_the_weight_criterion.py`, print the same warning on stderr, from sympy's
polynomial routines; it does not affect the results. Their outputs in `outputs/` write the location of sympy as
`<site-packages>`, as the outputs of version 7 do.

Five programs added later in version 8 print a SymPyDeprecationWarning on stderr as well:
`section_13_1_the_legs_at_two_as_frobenius_orbits_and_the_graphs_of_the_letters_in_the_lambda_product.py`,
`section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two_as_stated.py`,
`section_13_4_propositions_13_4_36_to_13_4_38_the_classes_the_orbits_and_the_shortest_relations.py` and
`section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py` the same
warning, and `section_13_1_coefficients_counts_gluings_and_density.py` the warning that non-Expr objects in a Matrix are
deprecated, from sympy's matrices. Neither affects the results, and their outputs in `outputs/` write the location of
sympy as `<site-packages>`.

The programs of Propositions 13.2.67 and 13.2.69,
`section_13_2_proposition_13_2_67_the_walk_framing_fixes_u2_the_splitting_series_and_the_anchors_exact_checks.py` and
`section_13_2_proposition_13_2_69_vector_bundles_on_the_punctured_spectrum_extend_over_products_of_points_sources_and_exact_checks.py`,
have two parts. Part A reads at source the statements of the cited texts that the proposition uses, with line, page and
the sha256 of each text, in plain-text extractions of those texts kept in a folder named `sources` beside this folder;
the extractions are not part of this folder, and nothing in them is executed. When an extraction is missing, part A
prints one line saying that it is skipped, and part B, the exact checks, runs. The outputs in `outputs/` are of runs
with the extractions as they stood when the programs were written. Where the extraction of the text of Gleason, Ivanov
and Zillinger on meromorphic vector bundles on the Fargues-Fontaine curve is present, the program of Proposition 13.2.69
also reads there the closest statement of that text to the proposition, the rank-one case: one sentence in the proof of
its Proposition 7.4(3), whose only justification is the citation of two other texts, which the program finds in its
bibliography. Where that extraction is absent, it prints one line saying so. Its output in `outputs/` is of a run with
that extraction present.

The ten programs of version 6 that define tests also run under pytest, with the same checks (89 tests, 2.1 min):

```
python3 -m pytest front_matter_*.py section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py section_11_the_chords_at_every_place.py section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py
```

`appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py` has a function named `test_exact` that takes
arguments; the program is run with python3, not under pytest, which reports that function as an error.

### The programs added in version 9

The programs added in version 9 are run from this folder and find their modules and data in it. `SKIP`, in the loop above,
holds the 18 programs of version 9 that are run with arguments and the three whose recorded runs did not end. These are the
runs with arguments whose outputs are in `outputs/`; a program with several runs has one output file for each:

```
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 3 5 1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 3 5 -1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 7 3 2
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 7 5 -2
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 7 9 1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 7 13
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 9 5 -1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 11 7 3
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 11 7 -7 1-5
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 11 101 1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 11 227 3
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 13 7 -1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 15 17 1
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 17 3 -2
python3 section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py 31 3 -6 1-3
python3 section_13_11_the_hermitian_form_where_the_leg_moves_the_level_points_the_four_equations_and_two_examples.py full
python3 section_13_11_the_hermitian_form_where_the_leg_moves_the_level_points_the_four_equations_and_two_examples.py pilot
python3 section_13_11_the_kept_forms_over_the_series_ring_at_level_9.py 2
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 14 3 2
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 14 5 -2
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 18 11 1
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 18 5 -1
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 7 3 2
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 7 3 -4
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 7 5 4
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 7 5 -2
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 9 2 1
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 9 2 -5
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 9 5 5
python3 section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py 9 5 -1
python3 section_13_1_over_f2_the_pairs_with_legs_not_separated_the_fixed_vectors_of_degree_two_in_a_box.py 1 1
python3 section_13_1_over_f2_the_pairs_with_legs_not_separated_the_fixed_vectors_of_degree_two_in_a_box.py 2 1
python3 section_13_1_over_f2_the_pairs_with_legs_not_separated_the_two_leg_step_for_degree_two_in_boxes.py big
python3 section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py 14
python3 section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py 18
python3 section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py 7
python3 section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py 9
python3 section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py 14
python3 section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py 18
python3 section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py 7
python3 section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py 9
python3 section_13_4_proposition_13_4_45_the_module_of_relations_at_given_primes.py 433,617,881 900
python3 section_13_4_proposition_13_4_45_the_module_of_relations_at_the_odd_primes_in_a_range.py 3 400
python3 section_13_4_proposition_13_4_45_the_module_of_relations_at_the_odd_primes_in_a_range.py 400 700 240
python3 section_13_4_proposition_13_4_45p_the_moment_systems_in_the_signed_classes.py 29 31
python3 section_13_4_propositions_13_4_45b_and_13_4_45e_the_part_of_the_module_of_relations_at_the_small_primes.py 1100 1700
python3 section_13_4_propositions_13_4_45b_and_13_4_45e_the_part_of_the_module_of_relations_at_the_small_primes.py 120 1100
python3 section_13_4_propositions_13_4_45b_and_13_4_45e_the_part_of_the_module_of_relations_at_the_small_primes.py 3 120
python3 section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.py 3 700
python3 section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.py 4000 12000
python3 section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.py 700 4000
python3 section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_from_the_matrices.py 20
python3 section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_from_the_matrices.py 68
python3 section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_with_a_fast_exact_stage.py 132
python3 section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_with_a_fast_exact_stage.py 20
python3 section_13_4_the_octave_product_second_program_the_pairs_at_17_31_33_63_and_65_by_parity_classes_and_squaring.py 31 33 63 65
python3 section_13_4_the_octave_product_second_program_the_pairs_at_17_31_33_63_and_65_by_parity_classes_and_squaring.py 5 17
python3 section_13_4_the_octave_product_second_program_the_pairs_at_17_31_33_63_and_65_by_parity_classes_and_squaring.py 7 11 13
python3 section_13_4_the_octave_product_the_closing_pairs_at_the_five_primes_by_conjugates_with_tail_and_branch.py data/section_13_4_the_closing_pairs_at_the_levels_20_28_44_52_and_68.txt
python3 section_13_4_the_octave_product_the_levels_36_60_and_84_every_pair_on_unit_classes_at_9_15_and_21.py data/section_13_4_the_closing_pairs_at_the_levels_36_60_and_84.txt
python3 section_13_4_the_octave_product_the_words_at_36_60_and_84_from_the_matrices_screened_and_decided_exactly.py data/section_13_4_the_closing_pairs_at_the_levels_36_60_and_84.txt
python3 section_13_6_theorem_13_6_5_the_mirror_quotient_identity_and_its_census_at_the_prime_2.py 511
python3 section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle.py --numpy
python3 section_14_8_the_parts_read_from_the_graph_a_torus_premise_and_one_segment_removed.py --numpy
```

The three programs of the folder `the_two_orientations_the_leg_one_and_the_scalar_multiples/` are run from this folder as well:

```
python3 the_two_orientations_the_leg_one_and_the_scalar_multiples/section_13_12_the_scalar_multiples_of_the_twist_of_the_walk_and_the_coroot_bound.py
python3 the_two_orientations_the_leg_one_and_the_scalar_multiples/section_13_11_the_involution_exchanges_the_two_orientations.py .
python3 the_two_orientations_the_leg_one_and_the_scalar_multiples/section_13_11_the_twist_from_an_exchanged_idempotent_is_not_the_lifted_twist_at_the_leg_one_at_level_7.py
```

Some programs of version 9 write files into `data/`. The program of the genus writes the list of the rotation systems, which
it obtains from its kernel `section_14_8_every_rotation_system_of_a_drawing_on_nine_marks`, compiled first; the program of the
torus drawings writes `data/section_14_8_the_torus_drawings.json`, and the drawing program the two figures; two programs of
the closing pairs write the lists at the levels 20, 28, 44, 52 and 68 and at 36, 60 and 84; and the shell script writes the
148 parts of the enumeration on eighteen marks. Run again here, each of the programs wrote the file that `data/` holds. The
opening comment of each C file gives its command line; the parts of the recorded runs of the two enumerations on eighteen
marks are in `data/`.

### Appendix A

Appendix A, after the C files are compiled, in the order of the text, except where a program reads what another writes.
Each program's docstring gives its command line, its runtime and the programs it must follow. The runtimes are in the
tables below; the programs listed in the section Long runs take from half an hour to several hours in full.

```
mkdir -p work

# Appendix A.2: Propositions A.2.1 and A.2.2 and Table A.1
mkdir -p work/one_level_results
for N in $(seq 3 120) 124 128 148 164 172 188 212 236 244; do python3 appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py $N work/one_level_results; done
python3 appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.py
python3 appendix_a_2_second_program_the_closing_levels_above_30_and_level_63.py
python3 appendix_a_2_second_program_the_closing_words_from_3_to_120_and_the_nine_further_levels_redecided.py
python3 appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py 7
./appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate 3 120 6
./appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate list 124 128 148 164 172 188 212 236 244 -- 6

# Appendix A.3: Proposition A.3.8, Table A.2 and Theorem A.3.19
python3 appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py controls
python3 appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py full work/six_tuples_without_a_signing.json 4
./appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel direct 211 work/bad_mod_211.txt
./appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel direct 211 work/bad_211.txt
python3 appendix_a_3_second_program_the_six_tuples_without_a_zero_sum_free_signing.py
python3 appendix_a_3_second_program_the_sense_of_f0_the_field_of_b_and_the_squares_121_and_125.py
python3 appendix_a_3_the_lifts_of_the_bad_tuples.py lists closure bad classes lifts valuations
python3 appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py work/table_a_1_expanded
python3 appendix_a_3_second_program_the_case_c_lifts.py C 4

# Appendix A.4: Table A.3, Lemma A.4.4 and Proposition A.4.5
python3 appendix_a_4_the_lifts_that_satisfy_q.py 4
./appendix_a_4_the_lifts_that_satisfy_q_kernel 3 2 4
./appendix_a_4_the_prime_power_cases_kernel 3 2 work/prime_power_passing_3_2.txt
./appendix_a_4_the_prime_power_cases_kernel_threaded 13 2 4 work/prime_power_passing_13_2.txt
python3 appendix_a_4_the_prime_power_cases_flags_retested.py
python3 appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py
python3 appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli.py
python3 appendix_a_4_second_program_the_subclass_counts_at_121_and_169.py
python3 appendix_a_4_second_program_the_subclass_counts_by_class_filtering.py
python3 appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py validate
python3 appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py 11 13 17 19 23 29 31
python3 appendix_a_4_the_irrational_values_of_b_at_17_and_19_by_sturm_sequences.py
python3 appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py
python3 appendix_a_4_the_class_sizes_that_kappa_245_needs_at_17_and_19.py
python3 appendix_a_4_second_program_the_class_sizes_at_17_and_19_by_a_convolution.py
python3 appendix_a_4_the_case_c_lifts_by_17_and_19.py 7

# Appendix A.5: Lemma A.5.4, Propositions A.5.5 and A.5.6, Theorem A.5.7 and Table A.4
python3 appendix_a_5_the_pair_sieve.py
python3 appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py
python3 appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py
for a in "13 7 7" "13 7 13" "13 11 11" "13 11 13"; do ./appendix_a_5_third_program_the_pair_test_at_11_13_and_7_13 $a AB 4; done
python3 appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84.py
python3 appendix_a_5_every_word_at_143_and_182.py 8
python3 appendix_a_5_the_single_component_test_and_the_candidate_lists.py
python3 appendix_a_5_the_component_pair_sieve.py
python3 appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py
./appendix_a_5_second_program_the_component_pairs_kernel U O:5:1 data/orbits_for_the_component_pairs_kernel/reps_O_5_1_U.txt O:3:1 3
python3 appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py
python3 appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py
./appendix_a_5_second_program_the_binary_test_at_a_7_kernel 1
./appendix_a_5_second_program_the_binary_test_at_a_7_kernel 2
python3 appendix_a_5_second_program_the_single_test_at_125.py
python3 appendix_a_5_the_coarse_binary_condition_table.py
python3 appendix_a_5_the_full_binary_condition_table.py
python3 appendix_a_5_the_full_binary_single_test_at_a_5_and_a_6.py
python3 appendix_a_5_the_full_binary_proposition_on_every_closing_word.py
./appendix_a_5_second_program_the_full_binary_table pair 3 7 1 data/orbits_for_the_full_binary_table/reps_7.txt full
python3 appendix_a_5_the_triple_join.py
python3 appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.py
python3 appendix_a_5_the_pair_49_81.py
./appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side 81 49 data/orbits_for_the_pair_49_81/reps_81_chi0.txt data/orbits_for_the_pair_49_81/reps_81_chi1.txt work/survivors_81_49.txt
python3 appendix_a_5_three_odd_components_at_a_2.py
python3 appendix_a_5_the_odd_triple_5_7_9.py
python3 appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py
python3 appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py
python3 appendix_a_5_every_word_at_the_54_levels.py 8 294 work/the_54_levels.out.txt
printf '%s\n' 300 308 312 315 324 330 360 390 420 462 > work/ten_levels.txt
python3 appendix_a_5_every_word_at_listed_levels.py 8 work/ten_levels.txt work/ten_levels.out.txt
python3 appendix_a_5_every_word_at_540_660_780_and_1260.py 8 work/four_levels.out.txt
python3 appendix_a_5_second_program_the_twenty_levels.py 8 work/the_twenty_levels.out.txt
python3 appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py
python3 appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py
```

The first program of Appendix A.2 takes one level per run; at the levels 7, 9, 12, 14, 18 and 20, run from this folder,
it wrote files equal to those in `data/appendix_a_2_first_program_results/` apart from the field `seconds`. The
second programs of Proposition A.2.1 read the files in `data/`. The second program of the full binary table is run once
for each value of a and each component; its docstring lists the commands that make the table, and its output in
`outputs/` shows each of them. The bad-tuple kernels of Appendix A.3 are run in the modes their comments describe
(`direct`, `full`, `brutenorm`, `brutefull` and `lift`) at the primes and prime powers their docstrings name; their
outputs in `outputs/` show each command. The two programs of Theorem A.5.7 read the recorded outputs in `data/` and run
at once.

## What exit status 0 means

- Fifty-two programs exit with status 0 exactly when every check they count holds, and with a nonzero status
  otherwise: forty-three of the forty-seven programs of version 6, and nine programs added in version 7,
  `section_10_the_planted_control_with_the_frames_of_q8.py`, `section_11_the_valuations_of_beta_at_3.py`,
  `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py`,
  `appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py`,
  `appendix_a_4_the_prime_power_cases_flags_retested.py`,
  `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py`,
  `appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli.py`,
  `appendix_a_4_second_program_the_subclass_counts_at_121_and_169.py` and
  `appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py`. A few also print
  observations that are not counted; their docstrings say which lines these are. Three of the programs of version 6,
  `section_5_the_rank_two_drinfeld_modules_counted_by_degree.py`,
  `section_8_the_division_identity_at_every_divisor_prime_to_ten.py` and
  `section_11_the_ring_of_nine_and_the_levels_with_six_units.py`, print each check as HOLDS or FAILS and end with status
  1 when a check fails. Their docstrings said in version 6 that the exit status is 0 in every case; version 7 corrects
  the sentence in each docstring, and the programs are otherwise unchanged.
- Three programs of Appendix A.5 assert part of what they check and print the rest:
  `appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` asserts that the base has 1,851 divisors
  above 120 and that every level of class 5 is excluded in setting U, and prints the class counts;
  `appendix_a_5_every_word_at_540_660_780_and_1260.py` asserts the number of six-tuples at each level and stops if a
  control fails, and writes its verdicts; `appendix_a_5_second_program_the_twenty_levels.py` stops with an error if its
  kernel fails, and writes its CONTROL and TARGET verdicts.
- Fifty-five programs print their verdicts and exit with status 0 whatever they find:
  `section_6_the_frame_classes_and_their_axes.py`, which prints its check as HOLDS or FAILS; the three programs of
  version 6 that print their results without a verdict, `sections_4_5_second_program_the_step_on_andersons_motive.py`,
  `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py` and
  `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`, each printed line to be read against the statement
  it names; and the other fifty-one Python programs added in version 7, which print HOLDS or FAILS, PASS or FAIL, the
  agreement of two methods, or counts to be read against the statement, as each docstring says. For these a run is clean
  when no line reports a failure and the counts are those of the statement.
- The eleven C programs print counts, which are read against the statement; they exit with a nonzero status only on an
  error of usage, of a file or of the input.
- Of the two helper modules that can be run on their own,
  `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` exits with status 1 when
  the counts or the values of kappa at a level differ from Table A.1, and
  `appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py` prints its comparisons and
  exits with status 0 in every case.

`appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py` ends with the line
`ALL CONTROLS FAIL | ALL METHOD AGREEMENTS: True` in a correct run. Its control (1), the coarse class sums of the
closing six-tuples at 8, prints False: the level 8 is a power of 2, which Section A.5 excludes throughout ("N is not a
power of 2"), so neither Proposition A.5.1(B) nor the coarse classes apply there. Control (2) holds, and the two
methods agree.
`section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py` is run with `--true-lift` for the map of the
paper, psi_l: T -> T^l, i -> -i. Without the flag it uses the map T -> T^l that fixes i, which is not a Frobenius lift;
the nullities it finds are the same. Two of the five checks of
`section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py` compare the traces of solutions on the components
of levels 3 and 9, where no solution exists, so they hold without content; its docstring says so. On the component of
level 1 it uses the map that fixes i and finds the centralizer of the frame F, a space of the same dimension, 2 over
Q(i), as the space that Proposition 11.6(b) describes for psi_3.

In the runs reported below every program exited with status 0, and no printed verdict reported a failure apart from
control (1) above and the checks of four programs added in version 8 that test a statement in another form than the
paper's, described at the end of this section. In a run of version 7's folder as deposited, after its C files were
compiled, every program and configuration whose runtime in the tables below is under one minute was run again, with the
programs whose work files they read: 89 commands, three at a time, in 6.2 min. Each exited with status 0. Where
`outputs/` holds the output of the same command, the two agree as sets of lines, apart from times and the place of the
sympy installation in the warning above.

In the runs reported below, the first 74 programs added in version 8 and the eight helper modules of version 8 that can
be run on their own each exited with status 0. Each output was compared line by line with the output recorded when the
program was written, with the lines written by the shell and the times printed set aside, and 45 of the 81 with a
recorded output agree, the helper module that merges the records of the search runs apart from the path it prints for
each run folder, which here begins with `data/section_2_9_the_records_of_the_searches/`; the helper module
`section_13_4_library_the_orbits_of_the_closing_two_axis_words.py` was not run on its own when it was written, so there
is no recorded output to compare its output with. In the other 36, the lines that differ are of three kinds. Four print
the sha256 of a file of this folder that they import or read, which changed when the files were given their names here
and their docstrings were edited: the battery of Section 14.4,
`section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py`, prints the name and the
sha256 of the helper module it imports, the helper module
`section_14_4_library_the_crossings_of_the_line_stated_as_a_description.py` the sha256 of the helper module it imports,
and `section_13_2_proposition_13_2_3_every_lift_of_the_square_reaches_the_walk_through_the_two_legged_model.py` and
`section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py` the
name and the sha256 of the program of Proposition 13.2.3, part of which they run. Thirty-three print lines whose wording
was changed for this folder, where the recorded output names a program, a statement, a note or a folder otherwise than
this folder does; the number of such lines in each is given below, and apart from them and the sha256 their outputs
agree with the recorded ones. `section_2_9_lemma_2_23_the_bounds_on_the_crossings_against_every_search.py` reports
one run of the search more than its recorded output, a run made after that output was written.

- `section_2_9_corollary_2_25_the_necessity_form_on_the_family.py`: 1 line
- `section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py`: 1 line
- `section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py`: 1 line
- `section_2_9_theorem_2_27_prime_the_drawings_on_twenty_five_marks_on_a_second_engine.py`: 5 lines
- `section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py`: 5 lines
- `section_2_9_proposition_2_29_the_item_on_s_on_nine_marks_under_two_readings_of_p6.py`: 4 lines
- `section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py`: 3 lines
- `section_2_9_the_exchange_description_on_eighteen_marks.py`: 1 line
- `section_2_9_exchanges_of_four_chords_at_the_ends_of_the_descents_on_eighteen_marks.py`: 1 line
- `section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py`: 6 lines
- `section_9_proposition_9_18_prime_the_canonical_lift_over_r_and_the_sign_of_root_33.py`: 2 lines
- `section_9_proposition_9_18_double_prime_the_canonical_lift_at_levels_9_and_63.py`: 1 line
- `section_9_proposition_9_32_the_group_of_lifts_at_level_9_and_levels_14_and_18.py`: 1 line
- `section_9_proposition_9_29_uniqueness_of_the_crossing_lift_and_the_mirror_as_no_choice.py`: 1 line
- `section_13_1_proposition_13_1_2_the_figure_and_its_operations.py`: 1 line
- `section_13_1_proposition_13_1_7_the_canonical_lift_on_the_toric_line_keeps_its_leg_at_two_within_the_class.py`: 2
  lines
- `section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py`: 1 line
- `section_13_2_proposition_13_2_3_every_lift_of_the_square_reaches_the_walk_through_the_two_legged_model.py`: 2 lines
- `section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py`: 2
  lines
- `section_13_2_proposition_13_2_4_the_walks_cell_the_jet_tangent_spaces_and_the_finite_order_comparison.py`: 2 lines
- `section_13_2_proposition_13_2_9_the_serre_tate_normal_form_at_t_mu_at_every_finite_order.py`: 1 line
- `section_13_2_proposition_13_2_10_the_two_stable_lines_of_proposition_9_18_prime_split_the_walks_lattice.py`: 4 lines
- `section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py`:
  2 lines
- `section_13_4_lemma_13_4_4_the_weights_and_the_closing_sets.py`: 16 lines
- `section_13_4_lemma_13_4_4_the_parity_condition.py`: 4 lines
- `section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py`: 5 lines
- `section_13_4_rules_13_4_10_to_13_4_13_the_closing_rules_in_the_original_momenta.py`: 17 lines
- `section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7.py`: 4 lines
- `section_13_4_necessity_at_60_the_one_class_function_and_the_two_types.py`: 4 lines
- `section_13_4_necessity_at_84_and_60_the_class_conditions_modulo_4_and_the_reality_conditions.py`: 1 line
- `section_13_4_necessity_at_36_the_equation_in_sixth_roots_of_unity.py`: 8 lines
- `section_13_4_necessity_at_20_the_three_and_three_words_by_sign_polynomials.py`: 2 lines
- `section_13_4_library_necessity_at_60_and_20_the_residual_check.py`: 16 lines

The 30 programs added in version 8 for Propositions 9.34 to 9.36, Lemma 13.1.11 to Corollary 13.1.21, Lemma 13.2.14,
Proposition 13.2.16 and Lemma 13.2.20, Lemma 13.4.15 to Proposition 13.4.35 and Proposition 14.6 were run in the same
way, three at a time, after the runs above, and each exited with status 0. Their helper module,
`section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py`, prints nothing when run on its
own and exits with status 0. Eleven of the 30 exit with status 1 when one of their checks fails; the other 19 print each
verdict, and a run of one of them is read by the lines it prints. Each output was compared line by line with the output
recorded when the program was written, with the lines written by the shell and the times printed set aside. Twenty-five
of the 30 agree. In the other five the lines that differ, 15 in all, are print lines whose wording was changed for this
folder, where the recorded output names a program, a statement or a step of a proof otherwise than this folder does:

- `section_9_proposition_9_34_and_theorem_9_35_the_two_legs_at_level_seven_under_complex_conjugation_and_the_formal_lift_of_8v.py`: 3 lines
- `section_9_proposition_9_36_the_group_of_lifts_where_the_letter_is_not_the_frobenius_at_two.py`: 8 lines
- `section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py`: 2 lines
- `section_13_4_lemma_13_4_15_the_pure_pairs_and_the_last_orbit_of_the_range_test.py`: 1 line
- `section_13_4_proposition_13_4_35_the_class_conditions_at_25.py`: 1 line

Four of these programs end with the line `ALL HOLD: False`, as their recorded outputs do. In each, a check tests a
statement in another form than the paper's; a note in the docstring, dated 25 December 2026, says so, the output is kept
as printed, and every other check of the program holds.

- `section_13_4_lemma_13_4_26_and_theorem_13_4_27_the_steps_of_the_proof.py` expects the sum of the class sums to be 16
  at each of the 16 sign data of tail I. It is +16 at 10 of them and -16 at the other 6; Lemma 13.4.26 states +-16 for
  tail I, which is what the proof of Theorem 13.4.27 uses, and
  `section_13_4_lemma_13_4_26_second_program_the_sum_rule.py` checks it.
- `section_13_4_proposition_13_4_28_gausss_lemma_for_every_half_system.py` expects the product of sgn_H(1/x) over a half
  system H to be (-1/p), where it is -(-1/p); expects, at p = 5 with H = {1, 2} and u = 3, the signs +1 and -1 at t = 1
  and 2, where they are -1 and +1; and checks the scaling formula of the class sums without the one sign for the whole
  word that the paragraph on the twists at 20, 52 and 68 states. Gauss's lemma, Proposition 13.4.28(i), holds in every
  case, and `section_13_4_proposition_13_4_28_second_program_the_inversion_and_the_twisted_shift.py` checks the three
  statements as Proposition 13.4.28(ii) and that paragraph give them.
- `section_13_4_proposition_13_4_29_the_cosine_part_at_a_prime_power.py` expects six-tuples with C = 0 at both 15 and
  21. There are 3,072 at 15 and none at 21, as the paragraph after Proposition 13.4.29 states; the level 15 alone shows
  that the hypothesis on the odd part cannot be dropped.
- `section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py` expects, at every
  prime from 19 to 61 with one orbit, the element gamma_1 = z + 1/z to have order 2^m - 1. At p = 37 its order is
  (2^18 - 1)/3 = 87381, and `section_13_4_theorem_13_4_33_second_program_the_weight_criterion.py` checks, at every prime
  from 19 to 61, the weaker condition (W_p) that the proof of Theorem 13.4.33 uses.

The text of version 8 no longer cites these four programs, which the tables below mark superseded. It cites in their
place their corrected versions, whose names end in `_as_stated` and whose outputs end with `ALL HOLD: True`; their runs
are described at the end of this section.

The six programs added in version 8 for Propositions 9.37 to 9.39, Remark 9.40, Lemma 9.41 and Proposition 9.44, for
Lemmas 9.51 and 9.52 and Propositions 9.53 and 9.54, for Lemma 13.1.22 to Corollary 13.1.25, and for Theorem 13.1.28,
Proposition 13.1.30 and Remark 13.1.31 were run in the same way, from a copy of this folder, the program of Lemma
13.1.22 to Corollary 13.1.25 with the option --search, up to four at a time, and each exited with status 0. Three of
them exit with status 1 when one of their checks fails:
`section_9_proposition_9_39_the_saturation_criterion_the_formal_module_in_every_dimension_and_the_letter_at_level_seven.py`,
`section_13_1_commuting_partial_twists_bounded_by_two_alpha.py` and
`section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py`, the last two also when one of their
sections stops with an error; the other three print each verdict and, at the end, the number of checks that failed, and
a run of one of them is read by the lines it prints. Each output was compared line by line with the output recorded when
the program was written, with the lines written by the shell and the times printed set aside. The outputs of the
programs of Propositions 9.39 and 9.54 agree with it. In the other four the lines that differ, 15 in all, are print
lines whose wording was changed for this folder, where the recorded output names a program, a note or an earlier run, or
words a computation, otherwise than this folder does:

- `section_9_proposition_9_44_the_letter_five_at_level_seven_carried_across_the_galois_algebra_isomorphism.py`: 2 lines
- `section_9_proposition_9_53_the_letter_three_at_level_seven_graded_extensions_the_length_identity_and_the_count_six.py`: 1 line
- `section_13_1_commuting_partial_twists_bounded_by_two_alpha.py`: 9 lines
- `section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py`: 3 lines

Six programs added in version 8 were run again in the same way, after a docstring, a comment or a printed line of each
was reworded for this folder: `section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py`,
`section_13_4_necessity_at_36_the_equation_in_sixth_roots_of_unity.py`,
`section_13_4_necessity_at_84_and_60_the_class_conditions_modulo_4_and_the_reality_conditions.py`,
`section_13_4_necessity_at_84_the_product_lemma_and_the_fourteen_placements.py`,
`section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_searches.py` and
`section_9_proposition_9_18_double_prime_the_canonical_lift_at_levels_9_and_63.py`. Each exited with status 0, and each
output agrees with the output that `outputs/` held before, apart from the times printed and, in
`section_13_4_necessity_at_84_and_60_the_class_conditions_modulo_4_and_the_reality_conditions.py`, the printed line
counted above. The runtimes in the tables below are those of these runs.

The six programs added in version 8 for the proofs of Propositions 9.53 and 9.54, for Lemma 13.1.32 to Proposition
13.1.34, for Proposition 13.1.35 (two programs), for Proposition 13.2.11(iii) and the proof of Proposition 13.2.52, and
for the route of the open problem of subsection 13.3 on the letter 5 at levels 9 and 18 were run in the same way, from a
copy of this folder, up to two at a time, and each exited with status 0. Four of them, the three programs of subsection
13.1 and the program of Proposition 13.2.11(iii), exit with status 1 when one of their checks fails, the first three
also when one of their sections stops with an error; the other two print each verdict and, at the end, the number of
checks that failed. Each output was compared line by line with the output recorded when the program was written, with
the lines written by the shell and the times printed set aside. The outputs of the programs of Propositions 9.54 (the
sign of the twist) and 13.2.11(iii) and of the route agree with it. In the other three the lines that differ, 4 in all,
are print lines whose wording was changed for this folder, where the recorded output names a program otherwise than this
folder does:

- `section_13_1_the_restrictions_f_n0_have_separated_legs_for_every_f.py`: 2 lines
- `section_13_1_a_restriction_with_a_non_separated_first_order_solution.py`: 1 line
- `section_13_1_the_restriction_of_proposition_13_1_35_has_separated_legs.py`: 1 line

The nineteen programs added in version 8 for Lemma 9.56 and Proposition 9.57, for Propositions 13.1.37 to 13.1.47 and
the computations that the proofs of Theorems 13.1.23, 13.1.28 and 13.1.33 and of Corollary 13.1.25 cite, and for
subsection 13.4, four of them corrected versions of programs above, were run in the same way, from a copy of this
folder, up to three at a time, while the three outputs of version 7 described in the section The folders data/, work/
and outputs/ were made again, and each exited with status 0. Five of them, the programs of Propositions 13.1.37 to
13.1.44 and of the computations of subsection 13.1, exit with status 1 when one of their checks fails or one of their
sections stops with an error; together they count 184 checks, and none failed. The programs of Lemma 9.56 and
Proposition 9.57 and of Propositions 13.1.45 to 13.1.47 print each check as PASS or FAIL and, at the end, the number of
checks that failed, here 0. Eleven of the twelve programs of subsection 13.4 print their checks and end with the line
`ALL HOLD: True` or `ALL HOLD: False`, with status 0 unless an assertion stops them; each ended with `ALL HOLD: True`.
The twelfth, `section_13_4_necessity_at_28_44_52_and_68_the_decision_tables_transcribed.py`, computes nothing: it prints
the decisive lines of the recorded outputs of the four written-proof programs at 28, 44, 52 and 68 in the paper's
symbols, with the sha256 of each output. Each output was compared line by line with the output recorded when the program
was written, with the lines written by the shell and the times printed set aside. Fourteen agree with it. In the other
five the lines that differ, 13 in all, are print lines whose wording was changed for this folder, where the recorded
output names a program, or labels a section by the item of a review it answers, otherwise than this folder does:

- `section_13_1_restrictions_with_a0_s1_squared_c_and_with_n0_multiples.py`: 1 line
- `section_13_1_the_n0_multiples_with_omega_a_coboundary.py`: 1 line
- `section_13_1_coefficients_counts_gluings_and_density.py`: 9 lines
- `section_13_1_the_forms_s1_squared_c_over_f2.py`: 1 line
- `section_13_1_the_n0_multiples_over_f2.py`: 1 line

The nine programs added in version 8 for Remark 13.1.43, Propositions 13.1.48, 13.1.49 and 13.1.52, Remark 13.2.66,
Proposition 13.2.67 and Theorem 13.4.1 were run in the same way, from a copy of this folder, up to three at a time, the
program of Proposition 13.2.67 with the extractions of the texts it cites beside it as they stood when the program was
written, and each exited with status 0. Three of them, the program of Proposition 13.1.48 and the two programs of the
open cases of Remark 13.1.43, exit with status 1 when one of their checks fails or one of their sections stops with an
error; together they count 27 checks, and none failed. The programs of Remark 13.2.66 and Proposition 13.2.67 print each
check as HOLD or FAIL and, at the end, the number of checks and of those that failed, here 5 and 15 checks with none
failed, and exit with status 1 when one fails. The two programs of the third case over F_2 print, at each restriction,
the dimension of the first-order solution space and of its image in the non-separated coordinates, which the text reads;
they decide nothing themselves, and exit with status 0 unless an assertion stops them. The program of Theorem 13.4.1
ends with `ALL HOLD: True` or `ALL HOLD: False`, with status 0 unless an assertion stops it, and ended with
`ALL HOLD: True`. Its negative controls end with `ALL CONTROLS FAIL AS THEY MUST: True` when, for each of their three
changes, the changed text occurs once, the changed program exits with status 0, the tests the change bears on print
False and the program ends with `ALL HOLD: False`; they ended so. Each output was compared line by line with the output
recorded when the program was written, with the lines written by the shell and the times printed set aside. Six agree
with it. In the other three the lines that differ, 3 in all, are print lines whose wording was changed for this folder,
where the recorded output names a program otherwise than this folder does:

- `section_13_1_the_third_case_of_the_line.py`: 1 line
- `section_13_1_the_open_cases_at_the_first_order_one.py`: 1 line
- `section_13_1_the_open_cases_at_the_first_order_one_without_a_degree_bound.py`: 1 line

The program of Proposition 13.2.69 and the seven programs added last in version 8, the program of Proposition 13.1.49,
three for the leg space over the integers and the family over B, and three for the third case over F_2 with omega of
coboundary form or any omega, were run in the same way, from a copy of this folder, one at a time, the program of
Proposition 13.2.69 with the extractions of the texts it cites beside it as they stood when it was written, and each
exited with status 0. The program of Proposition 13.1.49 exits with status 1 when one of its checks fails or one of its
sections stops with an error; it counts 64 checks, and none failed. The program of Proposition 13.2.69 prints each check
as PASS or FAIL, exits with status 1 when one fails, and ended with `all checks passed` after 92 checks; run again
without the extractions, it printed the line that says part A is skipped in place of the checks of part A, the same part
B, and `all checks passed`. `section_13_1_the_idempotents_are_integral_at_2.py` prints each check as PASS or FAIL and,
at the end, the number of checks that failed, and exits with status 1 when one fails; it ended with `FAILS: 0` after 9
checks. `section_13_1_the_square_root_of_minus_231_and_the_bezout_check.py` prints its 4 checks in the same way and
ended with `FAILS: 0`; it exits with status 0 whatever it finds.
`section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py` prints its
checks in the same way, exits with status 0 whatever it finds, and ends with `FAILS: 1`. Of its 28 checks, 27 hold. The
one that fails is its check E1, the identity a p + b q = 1 with integers a and b for distinct primes p and q below 100.
The identity holds, and the check fails only because the program reads sympy's `gcdex(p, q)`, which returns (s, t, g)
with s p + t q = g, as (g, s, t). The program and its output are kept as they were run. The paper cites
`section_13_1_the_square_root_of_minus_231_and_the_bezout_check.py` for this identity, in the proof of Theorem
13.1.56(iv); that program makes the check again with sympy's order, for all distinct primes below 100, and it holds. The
three programs added last for the third case over F_2 print the coefficients they compute and, two of them, the truth
value of each identity they check, True in every case; they assert nothing, and exit with status 0 unless an error stops
them. Each output was compared line by line with the output recorded when the program was written, with the lines
written by the shell and the times printed set aside. Six agree with it. In the other two the lines that differ, 6 in
all, are print lines whose wording was changed for this folder, where the recorded output names a program otherwise than
this folder does or cites a line of a draft of the paper:

- `section_13_1_the_square_root_of_minus_231_and_the_bezout_check.py`: 4 lines
- `section_13_1_the_idempotents_are_integral_at_2.py`: 2 lines

## Programs and runtimes

Runtimes were measured on one machine (Intel Xeon W-2140B, 3.2 GHz, 16 logical processors). The programs of version 6
were timed one at a time, all on 21 December 2026 for version 6, with every program exiting with status 0; the 47 take
14.3 min one after another. The programs added in version 7 were timed with the number of threads or processes stated,
while other computations were running on the machine, so that some took 1.2 to 2 times the runtimes their docstrings
give. For a program whose full run is long, the table gives the recorded runtime of the full run, marked recorded, and
the runtime of the configuration run here; the section Long runs gives the sha256 of the recorded outputs. Files whose
names contain `second_program` or `third_program` belong to the independent programs described in the section after
it. Kernels and helper modules have a row each, which names the programs that run or import them.

The programs added in version 8 were timed on the same machine, three at a time, while other computations were running
on it; the six programs of Propositions 9.39, 9.44, 9.53 and 9.54, of Lemma 13.1.22 to Corollary 13.1.25 and of Theorem
13.1.28 to Remark 13.1.31, and the six programs run again with them, up to four at a time; the six programs of the
proofs of Propositions 9.53 and 9.54, of Lemma 13.1.32 to Proposition 13.1.35, of Proposition 13.2.11(iii) and of the
route for the letter 5 at levels 9 and 18, up to two at a time; the nineteen programs of Lemma 9.56 and Proposition
9.57, of Propositions 13.1.37 to 13.1.47 and the computations of subsection 13.1, and of subsection 13.4, up to three at
a time; the nine programs of Remark 13.1.43, Propositions 13.1.48, 13.1.49 and 13.1.52, Remark 13.2.66, Proposition
13.2.67 and Theorem 13.4.1, up to three at a time; and the program of Proposition 13.2.69 and the seven programs added
last, one at a time. Their tables give the arithmetic of each program as well.

Seven programs in the tables below are marked superseded, no longer cited: the text of version 8 no longer cites them,
and they stay in the folder with their outputs as they were run. Four are the programs that end with `ALL HOLD: False`
(section What exit status 0 means); the text cites in their place their corrected versions, whose names end in
`_as_stated`. The other three are `section_13_3_the_route_for_the_letter_five_at_levels_nine_and_eighteen.py`,
`section_13_4_lemma_13_4_4_the_weights_and_the_closing_sets.py` and
`section_13_4_necessity_at_36_the_equation_in_sixth_roots_of_unity.py`. One program is supplementary and is not cited by
the text:
`section_13_4_theorem_13_4_1_the_representatives_at_36_60_84_and_the_candidates_at_84_by_orbits_negative_controls.py`,
the negative controls of the program of Theorem 13.4.1.

Three more programs are superseded in version 9. `section_2_9_the_exchange_description_on_eighteen_marks.py` and
`section_2_9_exchanges_of_four_chords_at_the_ends_of_the_descents_on_eighteen_marks.py` sample descents on eighteen marks;
version 8 cited them, and version 9 decides the statement by an exhaustive enumeration. The first version of the program of
the twisted period, `section_13_2_the_twisted_period_the_identities_of_the_text_first_version.py`, did not end within ten
minutes, and the program after it in the table replaces it. Two programs of version 9 are kept with the output of a run that
was stopped, and no statement of the paper rests on them: `section_13_1_on_o_plus_o1_the_fixed_vector_of_degree_two_over_q.py`,
whose statement, Theorem 13.1.55zg over Q, is proved by hand, and
`section_14_4_the_systems_of_weights_that_write_the_count_weights_to_40.py`, in whose place the program to the weight 20
decides the range that Corollary 14.4e states. With the seven superseded programs above and the supplementary one, thirteen
of the 448 programs are not cited, and 435 are.

### Sections 2 to 11 and the front matter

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
| Lemma 2.23 | `section_2_9_lemma_2_23_the_bounds_on_the_crossings_against_every_search.py`, `section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_searches.py` | covered |
| Proposition 2.24 | `section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks.py`, `section_2_9_proposition_2_24_the_accounting_on_nine_marks.py` | covered, in two programs |
| Corollary 2.25 | `section_2_9_corollary_2_25_the_necessity_form_on_the_family.py`, `section_2_9_library_the_candidates_on_the_family_of_settings.py` | covered |
| Proposition 2.26 | `section_2_9_proposition_2_26_the_mirror_and_the_stabilizers.py`, `section_14_4_which_mirror_keeps_each_line_of_class_a.py` | covered, in two programs |
| Theorem 2.27 | `section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py`, `section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py`, `section_2_9_theorem_2_27_order_without_measure.py` | covered |
| Theorem 2.27′, with each premise needed | `section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py`, `section_2_9_theorem_2_27_prime_the_drawings_on_twenty_five_marks_on_a_second_engine.py` | covered |
| Corollary 2.28 and Proposition 2.29 | `section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py`, `section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py`, `section_2_9_proposition_2_29_the_item_on_s_on_nine_marks_under_two_readings_of_p6.py` | covered |
| Definition 2.30 and Proposition 2.31 | `section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py` | covered |
| Section 2.9, eighteen marks | `section_2_9_proposition_2_31_every_admissible_line_on_eighteen_marks_and_its_least_exchange.c`, `section_2_9_proposition_2_31_the_148_parts_of_the_enumeration_on_eighteen_marks.sh`, `section_2_9_proposition_2_31_the_number_of_lines_enumerated_by_inclusion_and_exclusion.py`, `section_2_9_proposition_2_31_the_148_parts_on_eighteen_marks_merged_and_every_listed_line_checked.py`, `section_2_9_proposition_2_31_second_program_the_exchanges_on_eighteen_marks.c` | covered (version 9) |
| Section 2.9, twenty-five marks | `section_2_9_v_is_needed_the_bound_for_the_scalar_through_the_twenty_marks_off_the_pentagon.py`, `section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_with_the_scalar_on_an_orbit_of_ten.py`, `section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_with_the_ten_other_closed_lines_as_the_vector.py`, `section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_on_their_passed_marks.py`, `section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py`, `section_2_9_theorem_2_27_prime_the_drawings_on_twenty_five_marks_on_a_second_engine.py` | covered |
| `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py` | Lemmas 2.19 and 2.20, Theorems 2.21 and 2.22, in whole numbers with a different count | 5 s |
| `section_2_second_program_the_figure_at_nine_marks.py` | Section 2.1 and Propositions 2.9 and 2.15 | under 1 s |
| `sections_4_5_second_program_the_step_on_andersons_motive.py` | Remark 4.2 and Proposition 5.2 | 4.2 min |
| `section_5_the_rank_two_drinfeld_modules_counted_by_degree.py` | Proposition 5.2 | under 1 s |
| `section_6_the_frame_classes_and_their_axes.py` | Proposition 6.4 | under 1 s |
| `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` | Proposition 6.8 | 4 s |
| `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py` | Lemma 6.6 and Theorem 7.3 | 10 s |
| `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py` | Propositions 6.3, 6.4, 6.5 and 7.4 | 10 s |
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
| `walk_library_zeta28_and_frames.py` | helper module: arithmetic in Z[zeta_28], the 24 rotations of the cube as unit quaternions with their classes, the letters of the walk and their products | imported by `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` |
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
| `section_10_the_lattice_decides_where_the_modification_over_2_sits.py` | Proposition 10.6 and Remark 10.7 | 53 s |
| `section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py` | Remark 10.7 | 3 s |
| `section_10_the_planted_control_with_the_frames_of_q8.py` | Remark 10.7 (the planted control of check 4 of the octahedral-lattice program, which it imports) | 3 s |
| `section_10_second_program_the_move_of_each_lattice_computed_directly_modulo_pi.py` | Remark 10.7 | 1 s |
| `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | Proposition 11.3, Remark 11.4, Corollary 7.2 and Proposition 6.3 | under 1 s |
| `section_11_the_chords_at_every_place.py` | Proposition 11.5 | 8 s |
| `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py` | Proposition 11.6 and Lemma 6.6 | 3.5 min (with --true-lift) |
| `section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py` | Proposition 11.6 | 7 s |
| `section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py` | Proposition 11.6 | 16 s |
| `section_11_the_frobenius_lift_at_the_ramified_prime_and_the_units_of_the_torsion_extension.py` | Section 11 (the Frobenius lift at the ramified prime) and Proposition 11.6(a), (b) and (e) | 1 s |
| `section_11_second_program_the_frobenius_at_the_ramified_prime_on_every_component_by_rank_and_resultants.py` | Proposition 11.6 | 40 s |
| `section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py` | Proposition 11.6(c), (d) and (e), and Section 11 (the Frobenius lift; a root of 8x^6 - x^3 + 8) | 27 s |
| `section_11_second_program_the_first_polynomial_by_split_primes_and_the_form_of_d_at_7_14_and_18.py` | Proposition 11.6(c) | 14 s |
| `section_11_the_components_of_the_ring_and_its_torsion_units.py` | Section 11 (the components of S (x) Q and the units of the torsion extension) and Proposition 11.6(b) and (d) | 19 s |
| `section_11_the_valuations_of_beta_at_3.py` | Section 11 (the valuations at 3 of a root beta of 8x^6 - x^3 + 8, after the proof of Proposition 11.6) | 1 s |
| `front_matter_the_reference_mark_is_the_one_frobenius_fixed_mark_through_every_level.py` | Proposition O | under 1 s |
| `front_matter_the_lines_steps_and_units_are_exact.py` | the product of the chords from one mark; the chords and the two lengths of the measured figure; steps 2 to 5 of the third section of the front matter | 5 s |
| `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` | the identity of a repeated step; the remainders of one divided by N | under 1 s |
| `front_matter_the_marks_carry_the_product_formula_at_every_place.py` | the product formula at every place: the least level of Proposition 2.5 for every prime below 10,000; the chords to the polygon of p marks | 11 s |

### Section 2.9

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_2_9_lemma_2_23_the_bounds_on_the_crossings_against_every_search.py` | Lemma 2.23 | exact integer counts, read from the records of the search runs in data/ through the helper module of the merged records | under 1 s |
| `section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_searches.py` | Lemma 2.23; the paragraph on eighteen marks (the eight admissible lines with 21 crossings) | exact finite enumeration on the drawings of the helper module of Definitions 2.1 and 2.2, compared with the records of the search runs; it shares no code with the C search | 20.0 min |
| `section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks.py` | Proposition 2.24 | exact finite enumeration | under 1 s |
| `section_2_9_proposition_2_24_the_accounting_on_nine_marks.py` | Proposition 2.24 | exact finite enumeration, each step against the traced strokes | under 1 s |
| `section_2_9_corollary_2_25_the_necessity_form_on_the_family.py` | Corollary 2.25 | exact finite enumeration | 42 s |
| `section_2_9_proposition_2_26_the_mirror_and_the_stabilizers.py` | Proposition 2.26 | exact; a backtracking search and brute force over the 9! relabellings | under 1 s |
| `section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py` | Theorem 2.27 (Step 5) | exact finite enumeration (S for n = 2 to 400, V for p = 3 to 8) | under 1 s |
| `section_2_9_theorem_2_27_order_without_measure.py` | Theorem 2.27 (Step 5) | exact finite enumeration with the order of the passage alone, on an engine written without measure; seeded renamings of the marks (seeds 24122026 and 7) | 41 s |
| `section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py` | Theorem 2.27 (Step 5), Corollary 2.28, Proposition 2.29 | exact finite enumeration | 5 s |
| `section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py` | Theorem 2.27′; the list of premises needed without P6; the paragraph V is needed (twenty-five marks) | exact finite enumeration; on twenty-five marks a seeded random search (seed 20261224) | 38 s |
| `section_2_9_theorem_2_27_prime_the_drawings_on_twenty_five_marks_on_a_second_engine.py` | the list of premises needed without P6; the paragraph V is needed (twenty-five marks) | exact, on the drawings of the helper module of Definitions 2.1 and 2.2; a seeded sample (seed 20261225) | under 1 s |
| `section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py` | the paragraph on the two classes of U′ (the orbit form); Proposition 2.29 | exact finite enumeration | 9 s |
| `section_2_9_proposition_2_29_the_item_on_s_on_nine_marks_under_two_readings_of_p6.py` | Proposition 2.29 (the item on S on nine marks, under two readings of P6) | exact enumeration of the drawings on seven, eight and nine marks under three readings of P6, each drawing in one stroke recounted by a second tracer written in the program, which walks the curves and counts the crossings of chords by the positions of their ends; it reads the output in outputs/ and the source of the program of Theorem 2.27 with one switch for the vector and one for the scalar | 5 s |
| `section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py` | Definition 2.30, Proposition 2.31 | exact enumeration on 9, 12 and 15 marks, with numpy over chord sets; seeded samples and descents (seeds 20261226, 20261229 and 20261230) | 6.1 min |
| `section_2_9_the_exchange_description_on_eighteen_marks.py` | superseded, no longer cited: the paragraph on eighteen marks of version 8 (E_3 on the eight lines with 21 crossings; the 2,000 descents) | exact, on seeded samples and descents (seeds 20261224 and 20261225) | 18.1 min |
| `section_2_9_exchanges_of_four_chords_at_the_ends_of_the_descents_on_eighteen_marks.py` | superseded, no longer cited: the paragraph on eighteen marks of version 8 (the twelve lines with 26 or 29 crossings) | exact; replays seeded descents (seed 20261225) and a seeded sample on twelve marks (seed 20261231); numpy | 13.4 min |
| `section_2_9_v_is_needed_the_bound_for_the_scalar_through_the_twenty_marks_off_the_pentagon.py` | the paragraph on the bound on 25 marks, with the pentagon as the vector and the scalar's switch open: the two paths through a gap's four marks that avoid neighbours, a chord between neighbours closing with its arc, no closed switch giving one stroke; the paragraph on the fewest crossings on 25 marks: the 384 lines with five chords between gaps, 35 to 45 crossings with the pentagon | exact finite enumeration of the 768 sequences (384 closed lines), with the curve counter and crossing count of the Section 14.4 battery | under 1 s |
| `section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_with_the_scalar_on_an_orbit_of_ten.py` | the paragraph on the fewest crossings on 25 marks: with the scalar on an orbit of ten, the fewest crossings under the nine settings of U′, 25 with the pentagon (285 drawings for each orbit) and 30 with the pentagram | exact finite enumeration of the 181,439 closed lines through ten marks other than their polygon, under the nine settings of U′, with the curve counter and crossing count of the Section 14.4 battery | 5.2 min |
| `section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_with_the_ten_other_closed_lines_as_the_vector.py` | the paragraphs on the bound and on the fewest crossings on 25 marks: the ten other closed lines through the five marks, two orbits of five under the turns whose representatives the mirror through 25 keeps and no turn does; with the scalar through four, six or eight marks, the fewest crossings, 11 on eight drawings for 25-10-5-20-15 and none at 11 or fewer for 25-5-15-10-20; the pentagram's 384 lines with five chords between gaps (40 to 60 crossings); the pentagram's sides crossed by chords within a gap and between gaps | exact finite enumeration of every closed line through four, six and eight marks made of the pairs {a, 25 - a} (45, 120 and 210 sets) under the nine settings of U′, and of the pentagram's 768 sequences (384 lines), with the curve counter and crossing count of the Section 14.4 battery | 1.6 min |
| `section_2_9_v_is_needed_the_drawings_on_twenty_five_marks_on_their_passed_marks.py` | the paragraph on what P5 leaves on 25 marks: the eight drawings with 11 crossings on 25-10-5-20-15 are one drawing on nine passed marks (V V S V S S V S V), in one stroke with 11 crossings and kept by the mirror through its start, and the forty under the five turns reduce to it; with the pentagon, the 285 drawings with 25 crossings are drawings on fifteen passed marks, 31 up to the ten maps, five of them kept by the mirror | exact finite enumeration: the eight drawings reduced to their passed marks and compared under the eighteen maps of the nine-mark circle; on the fifteen-mark circle, the 181,439 closed lines through the ten places off the pentagon under the nine settings of U′, with the curve counter and crossing count of the Section 14.4 battery | 31 s |
| `section_2_9_library_the_drawings_of_definitions_2_1_and_2_2.py` | helper module: the drawings of Definitions 2.1 and 2.2, their crossings and closed curves | exact, finite | imported by `section_2_9_corollary_2_25_the_necessity_form_on_the_family.py`, `section_2_9_exchanges_of_four_chords_at_the_ends_of_the_descents_on_eighteen_marks.py`, `section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_searches.py`, `section_2_9_library_the_candidates_on_the_family_of_settings.py`, `section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py`, `section_2_9_proposition_2_24_the_accounting_on_nine_marks.py`, `section_2_9_proposition_2_24_the_one_drawing_at_nine_and_eight_marks.py`, `section_2_9_proposition_2_26_the_mirror_and_the_stabilizers.py`, `section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py`, `section_2_9_proposition_2_29_the_item_on_s_on_nine_marks_under_two_readings_of_p6.py`, `section_2_9_theorem_2_27_order_without_measure.py`, `section_2_9_theorem_2_27_prime_the_drawings_on_twenty_five_marks_on_a_second_engine.py`, `section_2_9_theorem_2_27_prime_without_p6_and_the_start_read_off_the_drawing.py`, `section_2_9_theorem_2_27_with_one_switch_for_the_vector_and_one_for_the_scalar.py`, `section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py` |
| `section_2_9_library_the_drawings_on_3k_marks_with_every_switch_open.py` | helper module: the setting (3k, 3) with every switch open, two curve counts | exact, finite | imported by `section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py`, `section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py`, `section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py` |
| `section_2_9_library_the_merged_records_of_the_searches.py` | helper module (runs on its own, with the run folders of a search named on its command line): merges the records of a search run | exact integer counts | under 1 s (run); imported by `section_2_9_lemma_2_23_the_bounds_on_the_crossings_against_every_search.py`, `section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_searches.py` |
| `section_2_9_library_the_candidates_on_the_family_of_settings.py` | helper module (runs on its own): the candidates for P5 on the family of settings | exact finite enumeration | 42 s (run); imported by `section_2_9_corollary_2_25_the_necessity_form_on_the_family.py`, `section_2_9_theorem_2_27_with_the_forks_taken_each_premise_needed.py` |
| `section_2_9_library_the_no_uncrossing_property_on_nine_to_eighteen_marks.py` | helper module (runs on its own): the no-uncrossing property on nine to eighteen marks | exact enumeration on 9, 12 and 15 marks; on 18 marks seeded samples and descents (seeds 20261224 to 20261230) | 3.8 min (run); imported by `section_2_9_exchanges_of_four_chords_at_the_ends_of_the_descents_on_eighteen_marks.py`, `section_2_9_proposition_2_29_every_grouping_of_the_switches_n_with_u_prime_and_the_orbit_form.py`, `section_2_9_proposition_2_31_the_exchange_description_on_nine_to_fifteen_marks.py`, `section_2_9_the_exchange_description_on_eighteen_marks.py` |

### Section 9: the propositions added in version 8, cited in subsection 13.3

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_9_proposition_9_18_prime_the_canonical_lift_over_r_and_the_sign_of_root_33.py` | Proposition 9.18′, Theorem 9.25, Proposition 9.29, Remark 9.30 | exact, in K(omega), K = Q(zeta_7, i), omega^2 = -231, with fractions; 2-adic quantities modulo 2^160, every valuation read below that precision | 2.5 min |
| `section_9_proposition_9_18_double_prime_the_canonical_lift_at_levels_9_and_63.py` | Proposition 9.18″, Theorem 9.25, Lemma 9.27, Theorem 9.28, Proposition 9.29, Remark 9.30 | exact, in Q(zeta_9, i) and Q(zeta_63); 2-adic quantities modulo 2^160 | 2.3 min |
| `section_9_proposition_9_32_the_group_of_lifts_at_level_9_and_levels_14_and_18.py` | Remark 9.26, Remark 9.31, Proposition 9.32, Remark 9.33 | exact; 2-adic quantities modulo 2^256, the group computations modulo 2^208; seeded random unit constants (seed 20261224) | 1.4 min |
| `section_9_proposition_9_29_the_mirror_and_the_symmetry_clause.py` | Proposition 9.29 | exact, in Z[zeta_7, i][1/7] with fractions | 3 s |
| `section_9_proposition_9_29_uniqueness_of_the_crossing_lift_and_the_mirror_as_no_choice.py` | Proposition 9.29 | exact, with fractions and sympy | 10 s |
| `section_9_proposition_9_34_and_theorem_9_35_the_two_legs_at_level_seven_under_complex_conjugation_and_the_formal_lift_of_8v.py` | Proposition 9.34 (Part A of the program), Theorem 9.35 (Part B) | exact, in Q(zeta_n) and in Q(zeta_n)(omega), with omega^2 = -231 at levels 7 and 14 (n = 28) and -255 at levels 9 and 18 (n = 36), with fractions | 2.3 min |
| `section_9_proposition_9_36_the_group_of_lifts_where_the_letter_is_not_the_frobenius_at_two.py` | Proposition 9.36; level 9 with the letter 2, the case of Proposition 9.32, as a control | exact: integers modulo 2^64, above every valuation that occurs; seeded random unit constants (seed 20261224) | 14 s |
| `section_9_proposition_9_39_the_saturation_criterion_the_formal_module_in_every_dimension_and_the_letter_at_level_seven.py` | Proposition 9.39 and the ranks in the proof of Proposition 9.37 (Part A of the program); Proposition 9.38 and the formal torus after it (Part B); Remark 9.40 (i) and (iii) (Part C) | exact: integers, Gaussian integers modulo powers of 2 (every unit modulo pi^10; chi_cyc modulo 2^14), residues modulo 28, and F_64 = F_2[x]/(x^6 + x + 1); no floating point | under 1 s |
| `section_9_proposition_9_44_the_letter_five_at_level_seven_carried_across_the_galois_algebra_isomorphism.py` | Lemma 9.41 (Parts A and D of the program), Remark 9.40 (i) (Part B), the identifications of the proof of Proposition 9.44 (Parts C and E) | exact: W(F_8) = Z_2[x]/(x^3 + x + 1), W(F_4) = Z_2[w]/(w^2 + w + 1), O_F = Z_2[i] and Z_2[z]/Phi_28, modulo 2^64, above every valuation that occurs; elementary divisors on the truncations modulo u^11 and u^13; seeded random units (seed 20261225) | 4 s |
| `section_9_proposition_9_53_the_letter_three_at_level_seven_graded_extensions_the_length_identity_and_the_count_six.py` | Lemma 9.51 (Part F of the program), Lemma 9.52 (Part E), the numerical inputs of the proof of Proposition 9.53 (Parts A, B, D and G), the paragraph after Proposition 9.54 (Part C) | exact: W(F_8), W(F_4), O_F = Z_2[i], O_K = W(F_64)[i] and Z_2[z]/Phi_28, modulo 2^64; elementary divisors on the truncations modulo u^11 and u^13; lengths of modules over O_K[[u]] modulo (2, u^n) and (4, u^3); seeded random units and submodules (seed 20261225); with fractions and sympy | 18 s |
| `section_9_proposition_9_54_the_letter_three_integrally_the_residual_character_of_order_three_and_the_pro_two_closure_of_the_kummer_tower.py` | Proposition 9.54 (Parts A to E of the program), the paragraph after it (Part B), the count of Proposition 9.53 (Part F) | exact, with sympy: minimal polynomials and Eisenstein polynomials over Z[i], F_4 = F_2[w]/(w^2 + w + 1), the groups (Z/2^n)^x for n up to 40, and the recursion of Lang's theorem for 2 x 2 matrices to degree 12 | 2 s |
| `section_9_proposition_9_54_the_sign_of_the_lubin_tate_twist_and_the_criterion_of_pham_and_yin_for_the_letter_three.py` | the proof of Proposition 9.53 (Part A of the program), the proof of Proposition 9.54 (Part B), the criterion of Pham and Yin after Proposition 9.54 (Part C) | exact, with fractions and sympy: the dimension of H^1_f from the jumps at the embeddings of K, the Lubin-Tate series pi_0 X + X^4, and the sums of the criterion of Pham and Yin at the six residue embeddings | under 1 s |
| `section_9_proposition_9_57_the_letter_five_at_levels_nine_and_eighteen_over_k_zeta_31_with_q_32.py` | Lemma 9.56 (Parts A and F of the program), Proposition 9.57 (Parts B to E, G and H) | exact, with sympy: polynomials over F_2 and the fields F_32, F_64 and F_(2^30); the Lubin-Tate series pi_0 X + X^32 modulo Phi_31; the dimension of H^1_f from the field degrees; the sums of the criterion of Pham and Yin at the 30 residue embeddings; the discriminant of x^5 + x^2 + 1 | under 1 s |

### Subsection 13.1

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_13_1_proposition_13_1_2_the_figure_and_its_operations.py` | Proposition 13.1.2 (Sections 5 to 7 and 9 of the program) | exact: finite enumeration and exact arithmetic with sympy (seeded samples, seed 1) | 1.9 min |
| `section_13_1_proposition_13_1_2_the_twist_at_seven_nine_and_sixty_three.py` | Proposition 13.1.2 | exact, in Q(zeta_N, i) with denominators powers of 2, and 2-adic Hensel lifts of the factors of Phi_N modulo 2 to 2^40 | under 1 s |
| `section_13_1_proposition_13_1_3_and_theorem_13_1_4_the_twist_on_seven_tensor_seven.py` | Proposition 13.1.3 (Sections 1 and 2 of the program), Theorem 13.1.4 (Section 5) | exact: the component model of Q(zeta_7) (x) Q(zeta_7), class groups in Q(sqrt -231), translations computed in Q_2 and in Q(i, sqrt 7, sqrt 33), with sympy (seeded search, seed 7) | 30 s |
| `section_13_1_corollary_13_1_5_the_one_sided_unfoldings_and_the_letter_five.py` | Corollary 13.1.5 (Section 1 of the program) | exact: S-units of Q(i, sqrt 7, sqrt 33) and the commutant Q(i, sqrt -7)[V], with sympy | 9 s |
| `section_13_1_proposition_13_1_6_the_ghost_components_of_the_witt_space_and_where_they_meet.py` | Proposition 13.1.6 | exact: integer lattices and reduced Hermite normal forms, no floating point (seeded samples, seed 20261224) | 1 s |
| `section_13_1_proposition_13_1_7_the_leg_on_the_toric_line_and_where_it_can_go.py` | Proposition 13.1.7 | exact: polynomials in zeta_28 modulo Phi_28 with rational coefficients; numerical embeddings only as a second reading of an exact statement | 6 s |
| `section_13_1_proposition_13_1_7_the_canonical_lift_on_the_toric_line_keeps_its_leg_at_two_within_the_class.py` | Proposition 13.1.7 | exact, in Q(zeta_28)(omega), omega^2 = -231 | 9.5 min |
| `section_13_1_definition_13_1_8_the_residue_level_shtuka_its_family_over_the_leg_space_and_the_descent_at_two.py` | the paragraph before Definition 13.1.8 (cited, Part A of the program); Parts B to F compute the family of Proposition 13.1.9 and the descent of Proposition 13.1.10 | exact: sympy over Z and GF(2), GF(64) = F_2[u]/(u^6 + u^3 + 1), fractions in Q(zeta_28) | 15 s |
| `section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py` | Lemma 13.1.11 to Remark 13.1.17 | exact, with sympy and fractions: the class number of Q(zeta_28) by Minkowski's bound, norms as resultants with Phi_28, reduced binary quadratic forms of discriminant -132; elements of given norm found by a search with norms in complex floating point, each confirmed by its exact norm | 4 s |
| `section_13_1_clause_3_in_both_forms_and_the_uniqueness_step.py` | Proposition 13.1.16 (Sections 1 and 2 of the program) and Proposition 13.1.18 (Sections 3 and 4); clause 3 of Definition 13.1.1 in its two forms | exact: polynomials over Z[s1, s2] and F_2[s1, s2] with sympy and fractions; enumeration over F_2 and F_4 | 12 s |
| `section_13_1_commuting_partial_twists_bounded_by_alpha_have_separated_legs.py` | Theorem 13.1.20 and Corollary 13.1.21 (Sections 1 to 4 and 6 of the program); the field of Proposition 13.1.12(a) as an LMFDB record (Section 8) | exact: polynomials over Z[s1, s2] and F_2[s1, s2] with sympy; every pair of square-zero residues in four boxes of bounded degree, over F_2 and over Z with coefficients -1, 0 and 1, for the squaring and the cubing of the leg variables | 37 s |
| `section_13_1_commuting_partial_twists_bounded_by_two_alpha.py` | Lemma 13.1.22 (Sections 2 and 3 of the program), Theorem 13.1.23 (Section 4), Proposition 13.1.24 (Sections 1 and 5 to 7), Corollary 13.1.25 (Section 9); the second open item after Remark 13.1.26 (Sections 8, 11 and 12; Section 10 for its route) | exact: polynomials over Z[s1, s2] and F_2[s1, s2] with sympy, and over F_2 as bit-packed integers; every pair in finite boxes over F_2 and over Q; with --search, the searches over F_2 of Sections 11 and 12 | 3.1 min (with --search) |
| `section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py` | Theorem 13.1.28 (Sections 1 to 4 of the program), Proposition 13.1.30 (Sections 5 to 11), Remark 13.1.31 (Sections 5 and 9) | exact, with sympy: polynomials over Z[s1, s2] and Q, ideal membership by Groebner bases over Q and over F_2, linear systems over Q as DomainMatrix | 11.0 min |
| `section_13_1_the_restrictions_f_n0_have_separated_legs_for_every_f.py` | Lemma 13.1.32 (Section 1 of the program), Theorem 13.1.33 (Sections 1 to 6), Proposition 13.1.34 (Section 7) | exact, with sympy: polynomials over Z[s1, s2] and Q with symbolic coefficients, Groebner bases over Q and over F_2, the radical test over F_2, linear systems over Q as DomainMatrix; seeded random gamma (seed 20261225) | 4.8 min |
| `section_13_1_a_restriction_with_a_non_separated_first_order_solution.py` | Proposition 13.1.35: the relations below the first order that is not separated, the first-order solutions and the order 2 at the first order 1 | exact, with sympy: polynomials over Z[s1, s2] and Q; first-order solutions with entries of degree at most 4; coefficients of the order 2 generic of degree at most 3 | 3 s |
| `section_13_1_the_restriction_of_proposition_13_1_35_has_separated_legs.py` | Proposition 13.1.35: the orders k + 1 and k + 2 at the first orders k = 2, 3 and 4 | exact, with sympy: polynomials over Z[s1, s2]; coefficients of the orders k + 1 and k + 2 generic of degree at most 2 | 22 s |
| `section_13_1_restrictions_with_a0_s1_squared_c_and_with_n0_multiples.py` | Proposition 13.1.37 (Section 1 of the program), Proposition 13.1.38 (Sections 2 to 4), Proposition 13.1.39 (Section 5), Remark 13.1.41 (Section 6) | exact, with sympy: polynomials over Z[s1, s2] with symbolic coefficients, Groebner bases, first-order solutions of degree at most 5 over Q and at most 4 over F_2; integer square roots in the test of t^2 - 4 | 3.3 min |
| `section_13_1_the_n0_multiples_with_omega_a_coboundary.py` | Proposition 13.1.39: the frame g = I + gamma N0 at the first orders k = 1, 2 and 3 (Section 1 of the program), and four restrictions with theta outside the form of the proposition (Section 2) | exact, with sympy: polynomials over Z[s1, s2], phi and gamma of degree 2 with symbolic coefficients, Groebner bases | 4.4 min |
| `section_13_1_coefficients_counts_gluings_and_density.py` | Theorem 13.1.28 (Section 1 of the program), Theorem 13.1.23 (Section 2), Corollary 13.1.25 (Section 3), an example of the case of Proposition 13.1.42 (Section 4), Theorem 13.1.33 and Proposition 13.1.39 (Section 5) | exact, with sympy: the determinant of the matrix of Theorem 13.1.28 with generic entries; the census of twists over F_2 with the functions of `section_13_1_commuting_partial_twists_bounded_by_two_alpha.py`, which it loads; matrices over Z and modulo 2; the ranks of vectors of values at s1 and s1^2 | 35 s |
| `section_13_1_the_forms_s1_squared_c_over_f2.py` | Proposition 13.1.42 | exact, over F_2, with sympy: restrictions with entries of degree at most three, Groebner bases, and the first-order solutions of degree at most three | 38 s |
| `section_13_1_the_open_cases_at_the_first_order_one.py` | Remark 13.1.43: the items on the restrictions whose four matrices are multiples of N0 and on the third case over Z (at the first order k = 1, no non-separated first-order solution tried extends to the orders 2 and 3) | exact, with sympy: polynomials in s1 over Q; first-order solutions of degree at most three, coefficients of degree at most four | 1.6 min |
| `section_13_1_the_open_cases_at_the_first_order_one_without_a_degree_bound.py` | Remark 13.1.43: the items on the multiples of N0, on A0 = s1^2 I and on the third case over Z (Section 2 of the program, the low coefficients of the order 2 with no bound on the degree; Section 1 repeats the program above) | exact, with sympy: polynomials in s1 over Q; the coefficients of s1^m, m <= 4, of the equations of the order 2 | 1.8 min |
| `section_13_1_the_third_case_at_the_first_order_one_modulo_a_large_prime_and_over_f2.py` | the proof of Proposition 13.1.49 (omega = s1, s1^3 and s1 + s1^2), with the argument F2, which also computes one restriction with omega = 0; without it, the same first-order system over Q modulo a large prime | exact linear algebra in F_P: P = 2 with the argument F2, P = 2147483629 without it; entries of degree at most six | 1 s without the argument, under 1 s with F2 |
| `section_13_1_the_third_case_over_f2_with_omega_a_coboundary.py` | Proposition 13.1.52, in its proof, in the third case over F_2: omega = s1^4 + s1^3 and phi = 1, with (y0, y0') = (1, 0), the case the proof uses, and (0, 1) and (1, 1) | exact linear algebra in F_2, with the functions of the program above, which it imports | under 1 s |
| `section_13_1_the_n0_multiples_over_f2.py` | Proposition 13.1.44 (the first orders k = 1, 2 and 3) | exact, with sympy: polynomials over Z with phi and gamma of degree 2 with symbolic coefficients, read modulo 2; Groebner bases | 1.9 min |
| `section_13_1_the_legs_at_two_as_frobenius_orbits_and_the_graphs_of_the_letters_in_the_lambda_product.py` | Proposition 13.1.45 (Part B of the program), Proposition 13.1.46 (Part C), Proposition 13.1.47 (Part D); the six marks of 1/7 under multiplication by p (Part A) | exact, with sympy: permutations of the residues modulo 7 and 9, the factors of Phi_7 and Phi_9 modulo p, norms in Z[i] and Z[zeta_7] | under 1 s |
| `section_13_1_the_third_case_of_the_line.py` | Proposition 13.1.48 and the paragraph after its proof; the proof of Proposition 13.1.49 (the entries of Section 1 of the program, read modulo 2) | exact, with sympy: polynomials in s1 over Q | 6 s |
| `section_13_1_the_third_case_over_f2_with_omega_outside_the_form.py` | Proposition 13.1.49, the paragraph after its proof: each entry of the five steps of the proof under that step's hypotheses, with the entries of y, y' and their images under psi as independent symbols, and, for k <= 4, that the coefficients below the order k, in the span of I and N0, do not enter the system of the order k (Sections 1 to 3 of the program); of the 4,096 restrictions with phi and phi' of degree at most four and y0, y0' in F_2, omega is not of the excluded form at 3,968, and at each of these every solution of the equations of the order 1 with entries of degree at most eight is separated, with or without the determinant conditions (Section 4) | exact: polynomials over F_2, in sympy's polynomial rings over GF(2) with the entries and their images under psi as independent symbols, and as integers whose bits are the coefficients of the powers of s1 | 17 s |
| `section_13_1_the_coboundary_case_over_f2_the_frame_and_the_first_order_coefficient_of_the_determinant.py` | Lemmas 13.1.50 and 13.1.51(c), in the third case over F_2 with omega = s1^2 (gamma + psi(gamma)): the first-order system in the frame g = I + gamma N0 (part (a) of the program, Lemma 13.1.50), and the first-order coefficient of det M - delta^8, M the matrix of Theorem 13.1.28, along a family with constant entries, y0 = 1 and y0' = 0, in both forms (part (b), Lemma 13.1.51(c)) | exact: polynomials over GF(2) in sympy's polynomial rings, the images under psi as independent variables | under 1 s |
| `section_13_1_the_coboundary_case_over_f2_the_first_order_coefficient_in_general_and_the_series_check.py` | Lemma 13.1.51(c), in the third case over F_2 with omega of coboundary form: the first-order coefficient of det M - delta^8 in a general direction of the frame, in both forms (part (a) of the program); with the coefficients below the order k in the span of I and N0, the coefficients of det M - delta^8 below s2^k vanish and that of s2^k is the first-order coefficient along the family, for k = 1 to 5 (part (b)) | exact: polynomials over GF(2) in sympy's polynomial rings, the images under psi as independent variables | 2.6 min |
| `section_13_1_the_third_case_over_f2_the_first_order_coefficient_of_the_determinant_for_any_omega.py` | Lemma 13.1.51(c) for every omega, in the third case over F_2 with phi and phi' independent: the first-order coefficient of det M - delta^8 at a restriction, in both forms | exact: polynomials over GF(2) in sympy's polynomial rings, with the helper module below | under 1 s |
| `section_13_1_library_matrices_and_polynomials_over_f2_for_the_third_case.py` | helper module: 2 x 2 matrices over a commutative ring, the 6 x 6 matrix M of Theorem 13.1.28 in characteristic 2, its determinant and the first-order coefficient of a determinant; polynomials in s1 over F_2 as integers whose bits are their coefficients, psi, and the test whether h = s1^2 (kappa^2 + kappa), with kappa found by inverting the Artin-Schreier map | exact: GF(2), in sympy's polynomial rings and as integers | imported by `section_13_1_the_third_case_over_f2_the_first_order_coefficient_of_the_determinant_for_any_omega.py` |
| `section_13_1_the_leg_space_over_the_integers_the_prime_diagonal_and_the_relative_curve_through_z_zeta_28.py` | Propositions 13.1.58(v) and 13.1.59(i) and (ii), Remark 13.1.60, and the second constraint of the first open item in the paragraph on the leg space after Proposition 13.1.67, on the leg space over Z: for the 96 walks with the letter 3, Y and the two-step Q of the datum lie in GL_2(Z[zeta_28][1/2]) (part A of the program, Proposition 13.1.59(i)); the idempotents e+ and e- and the square root of -231 in Z_2 that makes the eight matrices of the family integral at 2 (part B, Proposition 13.1.59(ii)); Z[zeta_28]/(pi) = F_8 x F_8 and the 2-adic valuations 3 and -3 of the eigenvalues of V (part C, Proposition 13.1.58(v) and Remark 13.1.60); the graphs over (P+, P-) and their Frobenius shifts (part D, the second constraint, with Proposition 13.1.47(iii)); the prime diagonal (part E; its check E1 fails in the program, as the section What exit status 0 means explains, and `section_13_1_the_square_root_of_minus_231_and_the_bezout_check.py` makes it again, and it holds); the identification near the infinity end (part F) | exact: fractions in Q(zeta_28) and in Q(zeta_28, omega), omega^2 = -231; sympy over GF(2); integers, the 2-adic root of -231 to the modulus 2^96 | 20 s |
| `section_13_1_the_square_root_of_minus_231_and_the_bezout_check.py` | Theorem 13.1.56(iv) and Proposition 13.1.59(ii), in the leg space over Z: check E1 of the program above made again, for all distinct primes p, q below 100, s p + t q = 1 with (s, t, g) = gcdex(p, q) (part 1 of the program, Theorem 13.1.56(iv)); the integer t of part B of that program is congruent to 5 modulo 128, so it approximates the square root of -231 that Proposition 9.18′ fixes, and the other root exchanges e+ and e- (part 2, Proposition 13.1.59(ii)) | exact: integers, and fractions in Q(zeta_28, omega) | 9 s |
| `section_13_1_the_idempotents_are_integral_at_2.py` | Proposition 13.1.61(iii) and the paragraph after its proof, in the family over B: for the 96 walks with the letter 3, the idempotents e+ and e- are integral at every place over 2 (Proposition 13.1.61(iii)); (16V + 5)^2 = -231, Q sigma_9(V) = V Q and Y sigma_17(V) = V Y (the paragraph after the proof of Proposition 13.1.61); the change-of-generator identity holds when alpha = v phi(alpha) and fails when alpha = v phi(alpha) + 1 (Proposition 13.1.61(iii)) | exact: fractions in Q(zeta_28, omega), with the definitions of the program of the leg space above executed from its file | 25 s |

### Subsection 13.2

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py` | Proposition 13.2.3; the paragraph on the walk as ordinary (Newton point equal to Hodge point) | exact: fractions in Q(zeta_28); valuations from divisibility tests, cross-checked by norms | 14 s |
| `section_13_2_proposition_13_2_3_every_lift_of_the_square_reaches_the_walk_through_the_two_legged_model.py` | Proposition 13.2.3 | exact: polynomials over Q(zeta_28), coprimality by the Euclidean algorithm; it runs the part of the program of Proposition 13.2.3 before its V5 loop, read from that file | 16 s |
| `section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py` | Theorem 13.2.2, Proposition 13.2.3; the paragraph on the walk as ordinary (the projections) | exact: fractions in Q(zeta_28) and in Q(zeta_28)(r), r^2 = -231, sympy's Smith form over Z; the 2-adic root modulo 2^64; it reads and runs the same part of the program of Proposition 13.2.3 | 29 s |
| `section_13_2_theorem_13_2_2_the_letters_modulo_28_the_cartan_congruence_and_root_minus_231.py` | Theorem 13.2.2 | exact, with sympy | under 1 s |
| `section_13_2_proposition_13_2_5_the_level_9_chart_the_finite_orders_and_the_jet_order.py` | Proposition 13.2.5; the paragraph on level 9 | exact, with sympy; lattices counted over Z/2^N and over F_2[t]/t^N | 3 s |
| `section_13_2_proposition_13_2_4_the_walks_cell_the_jet_tangent_spaces_and_the_finite_order_comparison.py` | Propositions 13.2.4, 13.2.8 and 13.2.9 | exact, over F_2 and its jet rings; it reads and runs the same part of the program of Proposition 13.2.3 | 16 s |
| `section_13_2_proposition_13_2_9_the_serre_tate_normal_form_at_t_mu_at_every_finite_order.py` | Proposition 13.2.9 | exact, over F_2[eps]/(eps^n) for n = 2 to 8; seeded random elements (seed 20261224) | 3 s |
| `section_13_2_proposition_13_2_10_the_two_stable_lines_of_proposition_9_18_prime_split_the_walks_lattice.py` | Proposition 13.2.10(i) | exact: Q(zeta_28), and O_P / 2^64 at the two places of Q(zeta_28) over 2, each with both 2-adic roots of 33; it reads and runs the same part of the program of Proposition 13.2.3 and the local models of the program of Proposition 13.2.10 on the walk's lattice | 12 s |
| `section_13_2_proposition_13_2_10_the_walks_lattice_against_the_split_mu_ordinary_lattice_over_the_smallest_ring.py` | Proposition 13.2.10(ii) to (iv); Proposition 13.2.11 (the elementary divisors of W sigma(W) at both places) | exact: Q(zeta_28) for the trace and the elementary divisors; the finite rings O_P / 2^64, exact quotients of the completions at the two places over 2, for the contractions and the change of basis; Z_2[i] / 2^64, W(F_16)[i] / 2^14 and W(F_4096)[i] / 2^14 for the extensions; it reads and runs the same part of the program of Proposition 13.2.3 | 18 s |
| `section_13_2_propositions_13_2_11_and_13_2_12_the_two_contractions_over_a_perfect_ring_and_the_legs_of_characteristic_zero.py` | Proposition 13.2.11 (the iteration by sigma alone stops modulo pi^M after M/4 steps); Proposition 13.2.12 (the backward and forward products at xi = pi - [T]) | exact: finite sums c T^a i^e modulo pi^M over W(R)[i], R = F_2[T^(1/2^inf)], with c modulo 2^(M/2) and a dyadic; seeded random deformations (seed 122420262) | 3 s |
| `section_13_2_proposition_13_2_11_the_mu_ordinary_point_of_gl2_over_z2_with_bound_2_0.py` | Proposition 13.2.11(iii) (Parts A to D of the program), the proof of Proposition 13.2.52 (Part E) | exact: identities of rational functions at 400 random rational points, with fractions; residues modulo 2^24 in W(F_4) = Z_2[omega] and modulo 2^12 in Z_2; the lattices between 4 L0 and L0 for q = 2 and 4; seeded random samples (seed 20261225) | under 1 s |
| `section_13_2_proposition_13_2_12_the_serre_tate_iteration_at_a_moving_leg_in_the_equal_characteristic_analogue.py` | Proposition 13.2.12 (the equal-characteristic analogue with a moving leg) | exact: power series in t over F_2[eps]/(eps^n), n = 2 to 12, truncated at a degree D and repeated at D + 32; seeded random elements (seed 20261224) | 2 s |
| `section_13_2_question_13_2_13_the_teichmueller_carry_threshold_and_the_gauss_norm.py` | Lemma 13.2.14 and Proposition 13.2.16, for Question 13.2.13 | exact: elements of W(R)[i] modulo 2^N, R = F_2[T^(1/2^inf)], as finite sums with dyadic exponents, every digit exact modulo the power of T stated at each check; Witt addition against ghost components with sympy; seeded random products (seed 122420266) | 9 s |
| `section_13_2_lemma_13_2_20_the_forward_difference_is_not_surjective_on_the_tate_algebra_exact_checks.py` | Lemma 13.2.20 | exact: integers and fractions; Mahler coefficients and Stirling numbers, on seeded random rational polynomials (seed 20261225) | 28 s |
| `section_13_2_remark_13_2_66_frobenius_multiplies_the_radius_by_p_and_transports_bounds_inward_exact_exponents.py` | Remark 13.2.66 | exact: fractions, for p = 2 and a grid of radii | under 1 s |
| `section_13_2_proposition_13_2_67_the_walk_framing_fixes_u2_the_splitting_series_and_the_anchors_exact_checks.py` | Proposition 13.2.67: the identities of the framing and the splitting series (part B of the program, checks B1 to B6); part A reads at source the statements the proof uses | exact: the Gaussian rationals; part A reads plain-text extractions (section How to run) | under 1 s |
| `section_13_2_proposition_13_2_69_vector_bundles_on_the_punctured_spectrum_extend_over_products_of_points_sources_and_exact_checks.py` | Proposition 13.2.69, its proof: the factorization in the two-variable model Z[x, y] for N <= 8 and every monomial glueing entry, a glueing entry with two terms (N <= 10) and a presentation by idempotents that are not integral (part B of the program); part A reads at source the statements the proof uses and, where its extraction is present, the closest statement of the text of Gleason, Ivanov and Zillinger | exact: Laurent polynomials over Z in x and y; part A reads plain-text extractions (section How to run) | under 1 s |

### Subsection 13.3

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_13_3_the_route_for_the_letter_five_at_levels_nine_and_eighteen.py` | superseded, no longer cited: the route of the open problem on the crystalline extensions at levels 9 and 18 with the letter 5 (Parts A to D of the program) | exact, with sympy: the orbits of sigma^5, the order of 2 modulo 31, the linearization of the induced module on a model over Q[u], and the residual equation x^32 u = x | under 1 s |

### Subsection 13.4

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_13_4_proposition_13_4_2_the_levels_3_4_6_8_and_12.py` | Proposition 13.4.2 (Theorem 13.4.1 at 3, 4, 6, 8 and 12) | exact: values in Q(sqrt d) from sympy's radicals, T^2 compared with the exact decision modulo Phi_4N of the helper module; reads data/closing_words/ | 6 s |
| `section_13_4_proposition_13_4_3_the_levels_4n_reduce_to_two_axis_words.py` | Proposition 13.4.3 | exact: an identity of Laurent polynomials in six variables with coefficients in Q(zeta_8), with sympy; reads data/closing_words/ and the closing two-axis words in data/ | 27 s |
| `section_13_4_proposition_13_4_3_by_the_axes.py` | Proposition 13.4.3: the facts that its proof by the axes uses | exact: sympy matrices over Q(i, sqrt 2) and integers modulo 4n; the identity screened in floating point, to 1e-9, on 300 seeded six-tuples at each of the eight levels 4n (seed 20261225) | 1 s |
| `section_13_4_lemma_13_4_4_the_weights_and_the_closing_sets.py` | superseded, no longer cited: Lemma 13.4.4 | exact with sympy (the closed form of the 64 weights against the symbolic expansion); the closed form against the 2 x 2 matrix product in floating point, at 1e-9, on 400 seeded random words; the closing sets by a floating screen at 1e-6 followed by the exact decision of every word the screen keeps, compared with the closing two-axis words in data/ (seed 1) | 7 s |
| `section_13_4_lemma_13_4_4_the_parity_condition.py` | Lemma 13.4.4 | exact: integers modulo n and sympy's minimal polynomials | under 1 s |
| `section_13_4_lemmas_13_4_4_and_13_4_5_and_the_criteria_at_84_and_60_the_hand_derivations_checked.py` | Lemma 13.4.4, Lemma 13.4.5, and the criteria at 84 and 60 (the paragraph "Necessity at 60 is read from one class function on Z/5") | exact: integers, rationals and Laurent polynomials; 20,000 seeded six-tuples at each of 28, 44, 52 and 68 and at each of 20, 36, 60 and 84 (seed 20261225) | 29 s |
| `section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py` | Lemma 13.4.5, Rules 13.4.6 to 13.4.9; the paragraph on the derivation of the rules (all tuples at 20 and 36) | exact; seeded random tuples; reads data/closing_words/ and the closing two-axis words in data/ | 57 s |
| `section_13_4_rules_13_4_10_to_13_4_13_the_closing_rules_in_the_original_momenta.py` | the proof of Theorem 13.4.1, step 1 (the division at 28 and 52); Lemma 13.4.5, Rules 13.4.10 to 13.4.13; the paragraph on the derivation of the rules | exact, in Z[zeta_4p]; seeded random tuples; reads data/closing_words/, the closing two-axis words in data/ and the decisions at the representative placements in data/ | 54 s |
| `section_13_4_the_rules_derived_from_the_orbit_representatives.py` | the paragraph on the derivation of the rules (Rules 13.4.6 to 13.4.9) | exact | 3 s |
| `section_13_4_theorem_13_4_1_the_representatives_at_36_60_84_and_the_candidates_at_84_by_orbits.py` | Theorem 13.4.1, steps 1 and 2 of its proof: the representatives of the orbits of closing pairs at 36, 60 and 84 with their class functions (Rules 13.4.7 to 13.4.9), and the 2,880 candidates at 84 tested at all 720 placements and listed by orbits of placements | exact: integers and residues, and sympy's Jacobi symbol; each of the 72 elements of the group at each placement | 9 s |
| `section_13_4_theorem_13_4_1_the_representatives_at_36_60_84_and_the_candidates_at_84_by_orbits_negative_controls.py` | supplementary, not cited by the text: negative controls of the program above, three one-line changes, each of which must make the tests it bears on print False and the program end with ALL HOLD: False | runs each changed copy of the program above with the same interpreter, in a temporary folder of the system | 25 s |
| `section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7.py` | necessity at 84 (Rule 13.4.9): the splitting, the criterion, the five classes | exact: integer class functions on Z/7, over the 46,080 parity-allowed words and the 720 x 64 pairs (d, s); the splitting of the trace into the two class sums is also checked in floating point, at 1e-9, on 2,000 seeded random words of each tail (seed 20261224); reads the closing two-axis words in data/ | 1.1 min |
| `section_13_4_necessity_at_84_the_product_lemma_and_the_fourteen_placements.py` | necessity at 84 (Rule 13.4.9): the product lemma and the four candidates of each placement | exact | 14 s |
| `section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py` | necessity at 84 and 60 (Rules 13.4.9 and 13.4.8): the sum rule and its residues modulo 4 | exact (cyclotomic sums) | 6 s |
| `section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples.py` | Lemma 13.4.14; necessity at 84 (the orbits of the three rows) and at 60 (the row D = {3, 4}) | exact (cyclotomic sums) | 13 s |
| `section_13_4_necessity_at_60_the_one_class_function_and_the_two_types.py` | necessity at 60 (Rule 13.4.8): the class function on Z/5 and the two types | exact, except Lemma 60.1, which is checked in floating point on every parity-allowed word; reads the closing two-axis words in data/ | 45 s |
| `section_13_4_necessity_at_60_type_y_by_the_minority_places.py` | necessity at 60 (Rule 13.4.8): type Y | exact | under 1 s |
| `section_13_4_necessity_at_84_and_60_the_class_conditions_modulo_4_and_the_reality_conditions.py` | necessity at 84 and 60 (Rules 13.4.9 and 13.4.8): sign products and the normal form in type X | exact (cyclotomic sums) | 9 s |
| `section_13_4_necessity_at_60_type_x_the_residue_of_a1.py` | necessity at 60 (Rule 13.4.8): type X, the residue of A(1) modulo 4 | exact | under 1 s |
| `section_13_4_rule_13_4_8_the_class_functions_of_the_closing_rows.py` | Rule 13.4.8: each closing row at 60 certified by its class function | exact: fractions, with elements of Q(zeta_5) reduced modulo the fifth cyclotomic polynomial | under 1 s |
| `section_13_4_necessity_at_36_the_equation_in_sixth_roots_of_unity.py` | superseded, no longer cited: necessity at 36 (Rule 13.4.7): the equation in sixth roots of unity | exact, in Z[omega], omega = exp(2 pi i/3); reads the closing two-axis words in data/ | 12 s |
| `section_13_4_necessity_at_36_the_two_counts_by_pairing_type.py` | necessity at 36 (Rule 13.4.7): the counts of 36 and 18 vectors | exact | under 1 s |
| `section_13_4_necessity_at_36_and_proposition_13_4_36_the_equation_and_the_order_63_at_13.py` | necessity at 36: the equation Z + omega E4 = 0 and its reduction modulo 1 - omega (the paragraph "The residue vanishes exactly on the sixteen stated sign vectors"); the order 63 of gamma_1 at p = 13 | exact: elements of Z[omega] as pairs of integers, on all 46,656 pairs (t, s) | 17 s |
| `section_13_4_lemma_13_4_41_and_necessity_at_36_invariance_the_reduction_representatives_and_norms.py` | Lemma 13.4.41; the paragraph "Sufficiency follows from one closing pair in each orbit"; necessity at 36: the residue modulo 3 and its zeros on all 64 sign vectors; the maximal short divisors at the primes with one orbit up to 61 | exact: integers and polynomials over F_2; the coordinates of the helper module of the cosine and sine parts on 2,000 seeded six-tuples at each of the eight levels 4n (seed 20261225) | 37 s |
| `section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py` | necessity at 20 (Rule 13.4.6): the prime above 5 and the words in one class | exact, on all 4,096 words of each tail | 6 s |
| `section_13_4_necessity_at_20_the_three_and_three_class_sums.py` | necessity at 20 (Rule 13.4.6): the class sums of the three-and-three words | exact, with fractions | 2 s |
| `section_13_4_necessity_at_20_the_three_and_three_words_by_sign_polynomials.py` | necessity at 20 (Rule 13.4.6): the three-and-three words by sign polynomials | exact: sign polynomials with sympy; reads the closing two-axis words in data/ | 3 s |
| `section_13_4_necessity_at_28_44_52_and_68_the_parity_lemma.py` | necessity at 28, 44, 52 and 68 (Rules 13.4.10 to 13.4.13): the parity lemma | exact, in F_2[X]/(X^p - 1) and F_2(xi); reads the closing two-axis words in data/ | under 1 s |
| `section_13_4_necessity_at_28_44_52_and_68_the_class_conditions_modulo_4.py` | necessity at 28, 44, 52 and 68 (Rules 13.4.10 to 13.4.13): the class conditions modulo 4 | exact integer arithmetic | 31 s |
| `section_13_4_necessity_at_68_the_class_sets_of_the_written_proof.py` | necessity at 68 (Rule 13.4.13) | exact | under 1 s |
| `section_13_4_necessity_at_44_the_written_proof.py` | necessity at 44 (Rule 13.4.11) | exact, with fractions | under 1 s |
| `section_13_4_necessity_at_28_the_written_proof.py` | necessity at 28 (Rule 13.4.10) | exact, with fractions | under 1 s |
| `section_13_4_necessity_at_52_the_written_proof.py` | necessity at 52 (Rule 13.4.12) | exact | 4 s |
| `section_13_4_necessity_at_28_44_52_and_68_the_decision_tables_transcribed.py` | necessity at 28, 44, 52 and 68: the tables of the written proofs, transcribed into the paper's symbols (the paragraph "The tables that decide 28, 44 and 52"); run with this folder as its argument | none: it reads the recorded outputs of the four written-proof programs and prints their decisive lines with the sha256 of each | under 1 s |
| `section_13_4_lemma_13_4_15_the_pure_pairs_and_the_last_orbit_of_the_range_test.py` | Lemma 13.4.15; the range test after Lemma 13.4.14, which leaves the orbit of 123645 ++-+-- | exact, on all 720 x 64 pairs (d, s) and the 2,880 candidates | 10 s |
| `section_13_4_lemma_13_4_15_the_marks_of_123645.py` | Lemma 13.4.15: the numbers that the decision of the orbit of 123645 ++-+-- quotes | exact | under 1 s |
| `section_13_4_lemma_13_4_16_the_collapse_in_type_x_on_every_placement.py` | Lemma 13.4.16 | exact, on all 60 type-X placements and all 64 sign vectors | 1 s |
| `section_13_4_proposition_13_4_17_the_scalings_of_the_momenta.py` | Proposition 13.4.17 | exact, on all 262,144 tuples of units modulo 20; reads data/closing_words/ | 8 s |
| `section_13_4_proposition_13_4_17_the_eight_scalings_in_closed_form.py` | Proposition 13.4.17: the action of each unit modulo 20 on every tuple | exact, on all 262,144 tuples of units modulo 20 | 17 s |
| `section_13_4_proposition_13_4_17_the_dictionary_at_the_prime_5.py` | Proposition 13.4.17: the level 20 read with the dictionary at the primes of Lemma 13.4.5(ii) | exact, on all 262,144 tuples and the 4,096 pairs; reads data/closing_words/ | 14 s |
| `section_13_4_proposition_13_4_17_the_half_systems_and_the_square_roots_of_minus_one.py` | Proposition 13.4.17(iii) | exact, in the integers modulo p, at p = 3, 5, 7, 11, 13 and 17 | under 1 s |
| `section_13_4_lemma_13_4_18_the_half_turns.py` | Lemma 13.4.18 | exact: identity (2) by sympy expansion; the traces in Z[zeta_8n], from the helper module of the cosine and sine parts, on every tuple at n = 3, 5, 7 and 9; reads data/closing_words/ | 19 s |
| `section_13_4_propositions_13_4_19_to_13_4_25_the_inversion_and_the_characters.py` | Lemma 13.4.19, Propositions 13.4.20, 13.4.23 and 13.4.24, Remark 13.4.25 | exact: coordinates from the helper module of the cosine and sine parts, linear algebra with fractions; every six-tuple at 3, 4, 6, 7, 8, 9, 12, 14, 18 and 20, and every closing six-tuple and 20,000 seeded others (seed 20261224) at 28, 36, 44, 52, 60, 68 and 84; reads data/closing_words/ | 1.5 min |
| `section_13_4_corollary_13_4_21_level_3_by_the_cosine_and_sine_parts.py` | Corollary 13.4.21 (the level 3) | exact: coordinates from the helper module of the cosine and sine parts, on the 64 tuples | under 1 s |
| `section_13_4_proposition_13_4_22_level_8_case_by_case.py` | Proposition 13.4.22 | exact: arithmetic in Q(sqrt 2) with rational coordinates, and the trace in coordinates from the helper module of the cosine and sine parts, on all 4,096 six-tuples | 6 s |
| `section_13_4_proposition_13_4_24_the_gauss_sums_and_the_sign_of_minus_one.py` | Proposition 13.4.24; the paragraph "The proof divides at three places, each fixed by a property proved above" | exact: polynomial arithmetic modulo Phi_p, with sympy | under 1 s |
| `section_13_4_lemma_13_4_26_and_theorem_13_4_27_the_steps_of_the_proof.py` | superseded, no longer cited: Theorem 13.4.27: each step of the proof, and the pairs that satisfy the conditions modulo 8; Lemma 13.4.26: the transfer product and the zero sums of the tails Ga, Gb and Gc (for tail I, see the next program) | exact: integers and integer matrices | 53 s |
| `section_13_4_lemma_13_4_26_and_theorem_13_4_27_the_steps_of_the_proof_as_stated.py` | Lemma 13.4.26 and the paragraph after it (the sign for tail I); Theorem 13.4.27: each step of the proof; the paragraph "The modulus 16 cannot be lowered to 8 at 20, 28, 44 and 68"; in the form the paper states them | exact integer arithmetic, on every placement and sign datum at p = 5, 7, 11, 13 and 17 | 1.2 min |
| `section_13_4_lemma_13_4_26_second_program_the_sum_rule.py` | Lemma 13.4.26: the sum rule, +-16 for tail I (+16 at 10 sign data, -16 at 6) and 0 for the tails Ga, Gb and Gc | exact: integer matrices | under 1 s |
| `section_13_4_theorem_13_4_27_the_class_conditions_modulo_16.py` | Theorem 13.4.27 | exact integer arithmetic, on every placement and sign datum at p = 5, 7, 11, 13 and 17; at p = 19, 23 and 29, 20,000 seeded random placements each (seed 20261225) | 1.6 min |
| `section_13_4_proposition_13_4_28_gausss_lemma_for_every_half_system.py` | superseded, no longer cited: Proposition 13.4.28(i) and (iii); the paragraph on the twists at 20, 52 and 68 (for three of its checks, see the next program) | exact: integers modulo p, every half system at p = 5, 7, 11, 13 and 17; 3,000 seeded random pairs at each p (seed 20261225) | 30 s |
| `section_13_4_proposition_13_4_28_gausss_lemma_for_every_half_system_as_stated.py` | Proposition 13.4.28 and the paragraph on the twists at 20, 52 and 68, in the form the paper states them | exact: integers modulo p at p = 5, 7, 11, 13 and 17, every half system; 3,000 seeded random pairs at each p (seed 20261225) | 39 s |
| `section_13_4_proposition_13_4_28_second_program_the_inversion_and_the_twisted_shift.py` | Proposition 13.4.28(ii); the paragraph on the twists at 20, 52 and 68 | exact: integers modulo p, every half system at p = 5, 7, 11, 13 and 17; 3,000 seeded random pairs at each p (seed 20261225) | 1 s |
| `section_13_4_proposition_13_4_29_the_cosine_part_at_a_prime_power.py` | superseded, no longer cited: Proposition 13.4.29; the paragraph after it (the levels 15 and 21) | exact: coordinates from the helper module of the cosine and sine parts, ranks with sympy; the weights of the terms with l odd, powers of i, compared in complex floating point at 1e-12 | 20 s |
| `section_13_4_proposition_13_4_29_the_cosine_part_at_a_prime_power_as_stated.py` | Proposition 13.4.29 and the paragraph after it (the levels 15 and 21), in the form the paper states them | exact: integer weights from the exponent of i, and coordinates in Z[zeta_4N] from the helper module of the cosine and sine parts | 28 s |
| `section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py` | superseded, no longer cited: Lemma 13.4.30, Lemma 13.4.31(i), Proposition 13.4.32 and the table of Theorem 13.4.33 | exact: integers, and polynomials over F_2 as integers, factored modulo 2 with sympy; every multiset of classes at p <= 31, and at each prime from 37 to 61 those that pass the parity condition and 3,000 seeded others (seed 20261225) | 22 s |
| `section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two_as_stated.py` | Lemmas 13.4.30 and 13.4.31, Proposition 13.4.32 and the table of Theorem 13.4.33, in the form the paper states them | exact: integers, and polynomials over F_2 as bit strings; every multiset of six classes at the primes up to 31, and at each prime from 37 to 61 the passing multisets and 3,000 seeded others (seed 20261225) | 31 s |
| `section_13_4_theorem_13_4_33_second_program_the_weight_criterion.py` | Theorem 13.4.33: the weight criterion (W_p) at every prime from 19 to 61, with Lemma 13.4.31(ii) | exact: polynomials over F_2 as integers, factored modulo 2 with sympy; integers | under 1 s |
| `section_13_4_lemma_13_4_34_the_level_124_fails_by_the_signs.py` | Lemma 13.4.34 | exact integer arithmetic | under 1 s |
| `section_13_4_proposition_13_4_35_the_class_conditions_at_25.py` | Proposition 13.4.35 | exact: integer class sums and coordinates in Z[zeta_100] from the helper module of the cosine and sine parts, on all 3,200,000 six-tuples with m_1 = 1; 2,000 seeded six-tuples for the Galois action (seed 20261225) | 1.1 min |
| `section_13_4_propositions_13_4_36_to_13_4_38_the_classes_the_orbits_and_the_shortest_relations.py` | Propositions 13.4.36 to 13.4.38; the two fields of sixteen elements used in Proposition 13.4.36(i) and Proposition 13.4.40 | exact: integers, and polynomials over F_2 as bit strings, on all placements and sign data at p = 5, 7, 11, 13 and 17 | 33 s |
| `section_13_4_proposition_13_4_36_the_eight_multisets_at_17_fail_by_hand.py` | Proposition 13.4.36(iii): the eight multisets u.{1, 1, 1, 2, 2, 8} at 17, by hand | exact integer arithmetic: the class sums over the 64 sets J, on all 60 arrangements and 64 sign data | 1 s |
| `section_13_4_proposition_13_4_38_the_short_relations_reduced_to_products_of_at_most_six_binomials.py` | Proposition 13.4.38: at the eight primes with one orbit from 19 to 61, the products of at most six binomials (the paragraph after the proposition) | exact: polynomials over F_2 as bit strings, modulo z^p - 1 | 2 s |
| `section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers.py` | helper module: the exact decision of closing in Z[zeta_4N] | exact: elements of Z[zeta_K] as integer vectors reduced modulo Phi_K, and a modular method by images modulo a prime | imported by `section_13_4_library_the_two_axis_words_by_symbolic_expansion.py`, `section_13_4_proposition_13_4_2_the_levels_3_4_6_8_and_12.py`, `section_13_4_proposition_13_4_3_the_levels_4n_reduce_to_two_axis_words.py` |
| `section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py` | helper module: the hexagon form of the class sums of the two-axis words | exact | imported by `section_13_4_necessity_at_28_44_52_and_68_the_class_conditions_modulo_4.py`, `section_13_4_necessity_at_28_44_52_and_68_the_parity_lemma.py`, `section_13_4_necessity_at_28_the_written_proof.py`, `section_13_4_necessity_at_44_the_written_proof.py`, `section_13_4_necessity_at_52_the_written_proof.py`, `section_13_4_necessity_at_68_the_class_sets_of_the_written_proof.py` |
| `section_13_4_library_the_orbits_of_the_closing_two_axis_words.py` | helper module (runs on its own): the symmetries of the tails and the reading of the closing two-axis words | exact | 1 s (run); imported by `section_13_4_proposition_13_4_3_the_levels_4n_reduce_to_two_axis_words.py` |
| `section_13_4_library_the_two_axis_words_by_symbolic_expansion.py` | helper module: the 64 weights of the two-axis words by exact symbolic expansion | exact symbolic expansion with sympy | imported by `section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py`, `section_13_4_library_the_orbits_of_the_closing_two_axis_words.py`, `section_13_4_proposition_13_4_3_the_levels_4n_reduce_to_two_axis_words.py` |
| `section_13_4_library_the_axis_walk_at_level_4n.py` | helper module: the axis walk of a word at level 4n | entries of Z[zeta_8]/2 kept as complex floating values of small integers times powers of 2^(-1/2), each rounded and checked | imported by `section_13_4_library_the_two_axis_words_by_symbolic_expansion.py` |
| `section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py` | helper module: the closed form of the weights and the exact decision | exact: integer vectors on the power basis of Z[zeta_K] reduced modulo Phi_K; also a floating evaluation, T_float | imported by `section_13_4_lemma_13_4_4_the_weights_and_the_closing_sets.py`, `section_13_4_library_necessity_at_60_and_20_the_residual_check.py`, `section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py`, `section_13_4_necessity_at_20_the_three_and_three_class_sums.py`, `section_13_4_necessity_at_20_the_three_and_three_words_by_sign_polynomials.py`, `section_13_4_necessity_at_36_the_equation_in_sixth_roots_of_unity.py`, `section_13_4_necessity_at_60_the_one_class_function_and_the_two_types.py`, `section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7.py`, `section_13_4_rules_13_4_10_to_13_4_13_the_closing_rules_in_the_original_momenta.py`, `section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py` |
| `section_13_4_library_necessity_at_60_and_20_the_residual_check.py` | helper module (runs on its own): the symmetries Sym_G and the residual checks at 60 and 20 | exact: T^2 reduced modulo Phi_4n on every orbit of parity-allowed words; reads the closing two-axis words in data/ | 13 s (run); imported by `section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py` |
| `section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py` | helper module: the trace T(m) and its cosine and sine parts as integer coordinates on the power basis of Z[zeta_4N] | exact: integer arrays (numpy) reduced modulo the cyclotomic polynomial; sympy for the reduction matrices | imported by `section_13_4_corollary_13_4_21_level_3_by_the_cosine_and_sine_parts.py`, `section_13_4_lemma_13_4_18_the_half_turns.py`, `section_13_4_proposition_13_4_22_level_8_case_by_case.py`, `section_13_4_proposition_13_4_29_the_cosine_part_at_a_prime_power.py`, `section_13_4_proposition_13_4_35_the_class_conditions_at_25.py`, `section_13_4_propositions_13_4_19_to_13_4_25_the_inversion_and_the_characters.py` |

The docstrings of nine programs of subsection 13.4, and the printed lines of seven of them, number lemmas differently
from the paper, as Lemmas 20.1, 20.2 and 21.1 to 21.14. The table gives the paper's statement for each number.

| Number in the docstrings | The paper's statement |
|---|---|
| Lemma 20.1 (the prime above 5) | the paragraph "Necessity at 20 is read at the prime above 5": modulo 1 − ζ₅, T ≡ 8 tr G, which is 16 for the tail I and 0 for Gc |
| Lemma 20.2 (the one-class words) | the same paragraph: the words whose six entries lie in one class, of which 48 of the tail I and 24 of Gc close; step 5 after Theorem 13.4.1 |
| Lemma 21.1 (the splitting) | the paragraph "Necessity at 84 is read from one class function on ℤ/7": the trace splits as T = c(F_A + ζ₃F_B) |
| Lemma 21.2 (one class function suffices) | the same paragraph: B = A − Πs·Ā, and the criterion that follows, the word closes exactly when A is constant off 0, or A(r) − A(0) = μ·(r/7) off 0 |
| Lemma 21.3 (modulo the prime above 7) | "the prime above 7", named in the paragraphs on necessity at 84 and in step 2 after Theorem 13.4.1 |
| Lemma 21.4 (the residual check) | the check of the criterion at 84 on all 46,080 pairs (d, s), and the five classes of the closing pairs, in the paragraphs on necessity at 84; step 2 after Theorem 13.4.1 |
| Lemma 21.5 (six terms off 0) | the paragraphs on necessity at 84: off 0, A(r) is a sum of six signs, from three triples of values of sum r, the singleton −a_r and two pairs of sum −r |
| Lemma 21.6 (parity and determinacy) | not paired: the paper has its premises, A(r) a sum of six signs off 0 and A(0) a sum of seven, and not its conclusion, that two values off 0 are equal exactly when they are congruent modulo 7 |
| Lemma 21.7 (the product lemma) | Lemma 13.4.15: the six terms of A(r) multiply to g(r)·Πs·a_r a_(2r); and the paragraphs on necessity at 84: equal sums have equal products, so each of the 720 placements carries four candidates |
| Lemma 21.8 (g is read from the edges) | Lemma 13.4.15: g(r) = −(−1)^m(r), with m(r) summed over the six hexagon edges |
| Lemma 21.9 (the branch is read from the pairing) | not paired: no statement of the paper; at 84 the rows of step 2 after Theorem 13.4.1 decide every candidate by its computed class function |
| Lemma 21.10 (the value involution) | "the value involution", named in the paragraphs after Lemma 13.4.15 |
| Lemma 21.11 (the sum rule) | the sum rule for Σ_r A(r) with its residues modulo 4, named in the paragraphs on necessity at 84, and the sum rule of Lemma 13.4.26 |
| Lemma 21.12 (the candidates with Πs = −1) | not paired, as Lemma 21.9 |
| Lemma 21.13 (the closed forms with Πs = +1) | not paired, as Lemma 21.9 |
| Lemma 21.14 (the collapse) | Lemma 13.4.14 |

### Section 14.4

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py` | Definition 14.2 and Theorem 14.3 (the proof without a count); the paragraphs on the records of the returns; the paragraph on no choice and premises C and U′; the table of the thirty-one premises; the alternatives | exact: integers, finite enumeration, cyclotomic arithmetic and fractions; reads four notes in data/ for its twelfth test | 7 s |
| `section_14_4_which_mirror_keeps_each_line_of_class_a.py` | the paragraph on no choice and premises C and U′ (the six maps, the mirror of each line, the start fixed); Proposition 2.26 | exact finite enumeration | under 1 s |
| `section_14_4_the_turns_alone_and_the_lines_that_all_six_maps_keep.py` | the paragraph on no choice and premises C and U′ (the turns alone; the lines kept by all six maps) | exact finite enumeration, with the curve counter of the Section 14.4 battery | under 1 s |
| `section_14_4_library_the_crossings_of_the_line_stated_as_a_description.py` | helper module (runs on its own: its eight tests), imported by path after its hash is checked: the six lines on nine marks and a curve count | exact finite enumeration | under 1 s (run); imported by `section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py` |
| `section_14_4_library_the_premise_ledger_and_its_count.py` | helper module (runs on its own: its three tests), imported by path after its hash is checked: the curve count of the premise ledger | exact finite enumeration | under 1 s (run); imported by `section_14_4_library_the_crossings_of_the_line_stated_as_a_description.py` |
| `section_14_4_library_the_closure_and_the_requirements_of_the_logical_definition.py` | helper module (runs on its own: its sixteen tests), imported by path: the closure and the requirements of the logical definition | exact: integers and finite enumeration (a seeded sample, seed 20261224) | 30 s (run); imported by `section_14_4_library_the_premise_ledger_and_its_count.py` |

### Section 14.7

| Program | Statements checked | Arithmetic | Runtime |
|---|---|---|---|
| `the_chords_of_the_regular_nine_mark_circle_are_pairwise_incommensurable.py` | Proposition 14.6(3) | exact: minimal polynomials, with sympy | under 1 s |

### Appendix A.2

| Program | Statements checked | Runtime |
|---|---|---|
| `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | Propositions A.2.1 and A.2.2 and Table A.1 | one level per run; 86 s for the levels 3 to 70 in 4 processes; in one process, about 80 min for 71 to 120 and 88 min for the nine further levels |
| `appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.py` | Proposition A.2.1 and Table A.1 at the levels from 3 to 30 | 4.0 min |
| `appendix_a_2_second_program_the_closing_levels_above_30_and_level_63.py` | Proposition A.2.1 and Table A.1 at the levels 36, 44, 52, 60, 63, 68 and 84 | 14 min |
| `appendix_a_2_second_program_the_closing_words_from_3_to_120_and_the_nine_further_levels_redecided.py` | Proposition A.2.1 and Table A.1 | 2 s |
| `appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates.py` | helper module: the exact decision of Proposition A.1.3(i) by Galois coordinates | imported by the three programs above it |
| `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py` | Propositions A.2.1 and A.2.2 and Table A.1 | 1.8 min (7 threads) |
| `appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate.c` | Propositions A.2.1 and A.2.2 and Table A.1 | 4.9 min (6 threads; the three ranges of levels) |

### Appendix A.3

| Program | Statements checked | Runtime |
|---|---|---|
| `appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py` | Proposition A.3.8 | 69 s (4 processes); controls under 1 s |
| `appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c` | Proposition A.3.8 | 9.1 min (the primes to 211, the prime powers, the six squares by lifting); the six squares directly about 27 min |
| `appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel.c` | Proposition A.3.8 | 39 s |
| `appendix_a_3_second_program_the_six_tuples_without_a_zero_sum_free_signing.py` | Proposition A.3.8 and Table A.2 | 7.7 min |
| `appendix_a_3_second_program_the_sense_of_f0_the_field_of_b_and_the_squares_121_and_125.py` | Proposition A.3.8 and Table A.2 | 2.8 min |
| `appendix_a_3_the_lifts_of_the_bad_tuples_kernel.c` | Theorem A.3.19 | run by the next program |
| `appendix_a_3_the_lifts_of_the_bad_tuples.py` | Theorem A.3.19 | 5.9 min |
| `appendix_a_3_second_program_the_case_c_lifts_kernel.c` | Theorem A.3.19 and Proposition A.4.5 | run by appendix_a_3_second_program_the_case_c_lifts.py |
| `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` | helper module: the 64-term form of Lemma A.1.1 and the exact test of the closing six-tuples, imported by `appendix_a_3_second_program_the_case_c_lifts.py`, `appendix_a_4_the_lifts_that_satisfy_q.py` and `appendix_a_4_the_prime_power_cases_flags_retested.py`; run with an output folder, it expands the closing six-tuples of Table A.1, tests them exactly against its counts and values of kappa, and writes them with their hash tables | 27 s (run) |
| `appendix_a_3_second_program_the_case_c_lifts.py` | Theorem A.3.19 and Proposition A.4.5 | part C 8 s (4 threads); parts G and E about 27 and 28 min each with 6 threads |

### Appendix A.4

| Program | Statements checked | Runtime |
|---|---|---|
| `appendix_a_4_the_lifts_that_satisfy_q_kernel.c` | Table A.3 (the column Q), used in the proof of Proposition A.4.3 | 84 s from 9 to 289 (4 threads) |
| `appendix_a_4_the_lifts_that_satisfy_q.py` | Table A.3 (the column Q), used in the proof of Proposition A.4.3 | about 33 min |
| `appendix_a_4_the_prime_power_cases_kernel.c` | Table A.3 (the columns Q, (a'), (b') and (c')), used in the proof of Proposition A.4.3 | 5.7 min from 9 to 289 |
| `appendix_a_4_the_prime_power_cases_kernel_threaded.c` | Table A.3 (the columns Q, (a'), (b') and (c')), used in the proof of Proposition A.4.3 | 2.0 min at 169 and 289 (4 threads) |
| `appendix_a_4_the_prime_power_cases_flags_retested.py` | Table A.3 (the columns Q, (a'), (b') and (c')), used in the proof of Proposition A.4.3 | about 6 min to 289; more than an hour from 361 to 961 |
| `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py` | Table A.3 (the columns Q, (a'), (b') and (c') at 169 to 961), used in the proof of Proposition A.4.3 | about 11 min (14 threads) |
| `appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli.py` | Table A.3 (the columns bad forms, lifts and Q at 9, 27, 81, 25, 125 and 49) | 3 s |
| `appendix_a_4_second_program_the_subclass_counts_at_121_and_169.py` | Table A.3 (the columns bad forms, lifts and Q at 121 and 169) | 5.1 min |
| `appendix_a_4_second_program_the_subclass_counts_by_class_filtering.py` | Table A.3 from 9 to 169 | 3.9 min |
| `appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py` | helper module: the linear algebra over F_p for Table A.3, imported by `appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py`; run with the mode validate, it validates the method on Table A.3 | 56 s (mode validate) |
| `appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py` | Table A.3 from 121 to 961 and the shapes and class sizes used in the proof of Proposition A.4.3 | 12 s |
| `appendix_a_4_the_irrational_values_of_b_at_17_and_19_by_sturm_sequences.py` | Lemma A.4.4 (the factors of R_(n,kappa) with every root in [-16, 16]) | 64 s |
| `appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py` | Lemma A.4.4 (the factors of R_(n,kappa) with every root in [-16, 16]) | 31 s |
| `appendix_a_4_the_class_sizes_that_kappa_245_needs_at_17_and_19.py` | Lemma A.4.4 (the class sizes for kappa = 245) | 7 s |
| `appendix_a_4_second_program_the_class_sizes_at_17_and_19_by_a_convolution.py` | Lemma A.4.4 (the class sizes for kappa = 245) | 2 s |
| `appendix_a_4_the_case_c_lifts_by_17_and_19_kernel.c` | Proposition A.4.5 | run by the next program |
| `appendix_a_4_the_case_c_lifts_by_17_and_19.py` | Proposition A.4.5 | 3.5 min (7 threads) |

### Appendix A.5

| Program | Statements checked | Runtime |
|---|---|---|
| `appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py` | Lemma A.5.4 and Proposition A.5.5(iii) | 96 s |
| `appendix_a_5_second_program_the_binary_test_at_a_7_kernel.c` | The computation of Lemma A.5.4 | 2.0 min |
| `appendix_a_5_the_pair_sieve_kernel.c` | Proposition A.5.5(i) | run by `appendix_a_5_the_pair_sieve.py`, `appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py`, `appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84.py` |
| `appendix_a_5_the_pair_sieve.py` | Proposition A.5.5(i) | 2.4 min |
| `appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py` | Proposition A.5.5(i) | 22 s |
| `appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py` | Proposition A.5.5(i) | under 1 s (its own test); imported by `appendix_a_5_the_pair_sieve.py`, `appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84.py` |
| `appendix_a_5_third_program_the_pair_test_at_11_13_and_7_13.c` | Proposition A.5.5(i) | 7.0 min |
| `appendix_a_5_the_closing_words_and_the_pair_sieve_at_60_and_84.py` | The occupancy test of Definition A.5.3 at two primes, the test of Proposition A.5.5(i), on the closing six-tuples at 60 and 84 | 24 s |
| `appendix_a_5_every_word_at_143_and_182.py` | Proposition A.5.5(i) | 5.8 min with 15 threads (recorded); the controls and 182, with 3 threads: 1.7 min |
| `appendix_a_5_the_single_component_test_and_the_candidate_lists.py` | The single-component test of Definition A.5.3 at the odd components 3, 5, 7, 9, 11, 13, 25, 27, 49 and 81, and writes the lists used in the proof of Proposition A.5.5(ii) to (vii) | 2.0 min |
| `appendix_a_5_the_component_pair_sieve_kernel.c` | Proposition A.5.5(ii) | run by `appendix_a_5_the_component_pair_sieve.py`, `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py`, `appendix_a_5_the_single_component_test_and_the_candidate_lists.py`, `appendix_a_5_the_pair_49_81.py`, `appendix_a_5_three_odd_components_at_a_2.py`, `appendix_a_5_the_odd_triple_5_7_9.py`, `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py` |
| `appendix_a_5_the_component_pair_sieve.py` | Proposition A.5.5(ii) | 141 min with 5 processes, most of it at (25, 27) (recorded); the pairs (3, 5), (3, 7), (5, 7) and (7, 11): 11 s |
| `appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py` | Proposition A.5.5(ii) | under 1 s (its own test); imported by `appendix_a_5_the_component_pair_sieve.py`, `appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py`, `appendix_a_5_the_pair_49_81.py`, `appendix_a_5_three_odd_components_at_a_2.py`, `appendix_a_5_the_single_component_test_and_the_candidate_lists.py`, `appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra.py`, `appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra.py`, `appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py` |
| `appendix_a_5_second_program_the_component_pairs_kernel.c` | Proposition A.5.5(ii), at the pairs of components of its proof other than (25, 27) | 62 timed runs over 31 of its pairs, 1,425 s in all, and the pairs (27, 49) and (25, 49), about 7 and 15 min (recorded); the pair (5, 3): under 1 s |
| `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py` | Proposition A.5.5(iii) | 24 min (recorded); controls (1) and (2) and the level 125: 17 s |
| `appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra.py` | The coarse binary condition joined to one odd component, used with Proposition A.5.5(iii) and the coarse binary table of Table A.4 | imported by `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py` |
| `appendix_a_5_the_binary_joint_kernel.c` | The coarse binary condition joined to one odd component, used with Proposition A.5.5(iii) and the coarse binary table of Table A.4 | run by `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py` |
| `appendix_a_5_second_program_the_single_test_at_125.py` | Proposition A.5.5(iii) | 14 s |
| `appendix_a_5_second_program_the_single_test_at_125_exact_reference.py` | Proposition A.5.5(iii), as the exact reference of appendix_a_5_second_program_the_single_test_at_125.py | imported by `appendix_a_5_second_program_the_single_test_at_125.py` |
| `appendix_a_5_the_full_binary_joint_kernel.c` | Proposition A.5.5(iv) | run by `appendix_a_5_the_full_binary_condition_table.py` |
| `appendix_a_5_the_full_binary_condition_table.py` | Proposition A.5.5(iv) | 11.7 min with 5 processes (recorded); control (2), the lists for a = 0 to 6, and the components 3 and 5: 3.1 min |
| `appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra.py` | Proposition A.5.5(iv) | imported by `appendix_a_5_the_full_binary_condition_table.py`, `appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py` |
| `appendix_a_5_the_full_binary_single_test_at_a_5_and_a_6.py` | Proposition A.5.5(iv) | 68 s |
| `appendix_a_5_the_full_binary_proposition_on_every_closing_word.py` | Proposition A.5.1(B), as the control in the proof of Proposition A.5.5(iv) | 43 s |
| `appendix_a_5_second_program_the_full_binary_table.c` | Proposition A.5.5(iv) | 52 s |
| `appendix_a_5_the_triple_join_kernel.c` | Proposition A.5.5(v) | run by `appendix_a_5_the_triple_join.py` |
| `appendix_a_5_the_triple_join.py` | Proposition A.5.5(v) | 13.5 min with 6 processes (recorded); controls (1) and (2) and the pairs (5, 11) and (7, 11) at a = 0: 29 s |
| `appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.py` | Proposition A.5.5(v) | 5 s |
| `appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py` | Proposition A.5.5(v) | imported by `appendix_a_5_the_triple_join.py` |
| `appendix_a_5_the_pair_49_81_kernel.c` | Proposition A.5.5(vi) | run by `appendix_a_5_the_pair_49_81.py` |
| `appendix_a_5_the_pair_49_81.py` | Proposition A.5.5(vi) | 1.9 min |
| `appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side.c` | Proposition A.5.5(vi) | the pair (81, 49): 1.8 min |
| `appendix_a_5_three_odd_components_at_a_2.py` | Proposition A.5.5(vii) | 68 min with 4 processes (recorded); the input check and one of the sixteen choices of characters at (3, 7, 11): 9 s |
| `appendix_a_5_the_odd_triples_kernel.c` | Proposition A.5.5(vii) | run by `appendix_a_5_the_odd_triple_5_7_9.py`, `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py`, `appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py` |
| `appendix_a_5_the_odd_triple_5_7_9.py` | Proposition A.5.5(vii) | 30 min (recorded); the parts A3 and B: 1 s |
| `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py` | Proposition A.5.5(vii) | 17 min (recorded); the control: under 1 s |
| `appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py` | Proposition A.5.5(vii) | 70 s |
| `appendix_a_5_every_word_at_a_level_kernel.c` | Proposition A.5.6(i), and Proposition A.5.5(i) at 143 and 182 | run by `appendix_a_5_every_word_at_143_and_182.py`, `appendix_a_5_every_word_at_the_54_levels.py`, `appendix_a_5_every_word_at_listed_levels.py` |
| `appendix_a_5_every_word_at_the_54_levels.py` | Proposition A.5.6(i) | 250 min with 15 threads for 44 levels (recorded); the controls and 125, with 3 threads: 7.7 min |
| `appendix_a_5_every_word_at_listed_levels.py` | Proposition A.5.6(i) | not recorded for its 10 levels; estimated at about 41 min with 8 threads, from the rate measured at 300; the controls with 126, and the controls with 300, with 3 threads: 2.7 min |
| `appendix_a_5_every_word_with_m2_below_half_kernel.c` | Proposition A.5.6(ii) | run by `appendix_a_5_every_word_at_540_660_780_and_1260.py` |
| `appendix_a_5_every_word_at_540_660_780_and_1260.py` | Proposition A.5.6(ii) | 1260 in 87 min with 15 threads in its last start, 540 in 5.7 min (recorded); the controls and 126, with 3 threads: 9 s |
| `appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field.c` | Proposition A.5.6(iii), and the totals and the values of kappa of Table A.1 at every level from 3 to 84 (the second program of the proof of Proposition A.2.1) | run by `appendix_a_5_second_program_the_twenty_levels.py` |
| `appendix_a_5_second_program_the_twenty_levels.py` | Proposition A.5.6(iii), with the totals and the values of kappa of Table A.1 at every level from 3 to 84 | 6.2 min with 8 threads (recorded); the controls from 3 to 84 and the level 150, with 8 threads: 11 s |
| `appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | Theorem A.5.7 and Table A.4 | under 1 s |
| `appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | Theorem A.5.7 and Table A.4 | 1 s |
| `appendix_a_5_the_coarse_binary_condition_table.py` | The coarse binary table of class 3 of Table A.4 (68 divisors in the proof of Theorem A.5.7) | 3.3 min |

## Programs added in version 9

The programs below were run for this folder, two at a time, while other computations were running on the machine, and exited
with status 0; the runtimes are those of these runs, and their outputs are in `outputs/`. Runtimes marked recorded are those
of the first runs: the enumeration on eighteen marks, in 148 parts and by the second program in 200 parts, was made once in
full, its parts are in `data/`, and one part of each was run again; and four programs were not run again. A program run with
arguments or in parts has a runtime for each run. Programs that count their checks print the number of checks that failed,
which is 0 in each output here; the result is read from the output together with the exit status.

### Section 2.9, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_2_9_the_weight_of_a_crossed_switch_the_polygon_and_the_premises_left_out.py` | The paragraphs on the settings of the polygon and on the weight of a crossed switch after Corollary 2.28; link 22 of the chain of Section 14.8 (2.9, 14.8) | 2 s |
| `section_2_9_proposition_2_31_every_admissible_line_on_eighteen_marks_and_its_least_exchange.c` | Proposition 2.31, the paragraph on eighteen marks (C program) | validation under 1 min; part 0 of 148: 175 s of cpu (recorded 255 s) |
| `section_2_9_proposition_2_31_the_148_parts_of_the_enumeration_on_eighteen_marks.sh` | Proposition 2.31, the paragraph on eighteen marks (the commands of the 148 parts) | 36 min (recorded) |
| `section_2_9_proposition_2_31_the_number_of_lines_enumerated_by_inclusion_and_exclusion.py` | Proposition 2.31, the paragraph on eighteen marks: the count 6,917,739,416 | under 1 s |
| `section_2_9_proposition_2_31_the_148_parts_on_eighteen_marks_merged_and_every_listed_line_checked.py` | Proposition 2.31, the paragraph on eighteen marks | 2 s |
| `section_2_9_proposition_2_31_second_program_the_exchanges_on_eighteen_marks.c` | Proposition 2.31, the paragraph on eighteen marks, second program (C) | 15 marks: 5 s pruned, 16 s unpruned; part 0 of 200: 76 s |

### Section 9, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_9_proposition_9_17a_the_local_data_place_by_place_at_levels_7_9_14_18.py` | Proposition 9.17a and the paragraphs after it | 3 s |

### Section 10, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_10_proposition_10_4_the_pairs_of_odd_levels_joined_as_seven_and_nine.py` | The census after Proposition 10.4 | 2 s |

### Section 11, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_11_proposition_11_9_an_explicit_extension_integral_at_3_at_levels_9_and_18_and_the_solutions_on_the_component_of_level_n_over_l.py` | Proposition 11.9 | 5.8 min |
| `section_11_library_exact_arithmetic_in_the_ring_of_the_levels_and_its_components.py` | helper module (11, 13.1) | imported by `section_11_proposition_11_9_an_explicit_extension_integral_at_3_at_levels_9_and_18_and_the_solutions_on_the_component_of_level_n_over_l.py` |

### Section 13.1, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_1_proposition_13_1_9a_the_residue_shtuka_checked_independently_and_the_extent_of_its_comparison_with_the_chain.py` | Proposition 13.1.9a | under 1 s |
| `section_13_1_proposition_13_1_54_the_pair_whose_legs_are_not_separated_over_f2.py` | Proposition 13.1.54; Theorem 13.1.28 (both forms of det M) | recorded output, not run again |
| `section_13_1_library_matrices_and_polynomials_over_f2_with_symbols_and_with_integers.py` | helper module | imported by `section_13_1_proposition_13_1_54_the_pair_whose_legs_are_not_separated_over_f2.py` |
| `section_13_1_the_family_for_the_letter_5_at_level_7_through_the_inverse_twist.py` | Propositions 13.1.68 to 13.1.71, Remark 13.1.73 | 94 s |
| `section_13_1_levels_9_and_18_the_relative_curve_through_z_zeta_36_and_the_family_at_2_with_one_leg.py` | Propositions 13.1.75 and 13.1.78 to 13.1.80 | 20 s |
| `section_13_1_the_shifted_tower_identity_for_drinfelds_lemma_with_one_leg.py` | Proposition 13.1.75(ii), the prime 3 | under 1 s |
| `section_13_1_levels_9_and_18_the_displacements_of_the_two_lifts_of_the_structure_at_2_for_the_letter_5.py` | Proposition 13.1.79 | 4 s |
| `section_13_1_the_phi_squared_identity_of_the_letter_5_square_at_level_7.py` | Theorem 13.1.106, the paragraph on the two lifts for the letter 5 | 6 s |
| `section_13_1_level_14_both_letters_the_integral_split_form_and_the_conjugation_of_the_inverse_twist_of_the_letter_5.py` | Theorem 13.1.106 at level 14 | 6 s |
| `section_13_1_the_four_leg_lift_of_the_letter_5_at_level_7_the_finite_inputs_of_its_definition_over_four_copies.py` | Proposition 13.1.110, Remark 13.1.73 | 7 s |
| `section_13_1_the_rings_z_zeta_28_and_z_zeta_36_their_places_over_2_the_letters_and_the_2_adic_roots.py` | Propositions 13.1.112 to 13.1.115, the rings (23 statements) | under 1 s |
| `section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py` | Propositions 13.1.112 and 13.1.113, the gluing | level 14 letter 3 lift 2 6 s; level 14 letter 5 lift minus 2 6 s; level 18 letter 11 lift 1 3 s; level 18 letter 5 lift minus 1 3 s; level 7 letter 3 lift 2 6 s; level 7 letter 3 lift minus 4 13 s; level 7 letter 5 lift 4 13 s; level 7 letter 5 lift minus 2 7 s; level 9 letter 2 lift 1 3 s; level 9 letter 2 lift minus 5 19 s; level 9 letter 5 lift 5 19 s; level 9 letter 5 lift minus 1 4 s |
| `section_13_1_where_the_route_stops_for_the_letter_5_when_its_own_crossing_is_used_with_the_frobenius.py` | Proposition 13.1.114 | 8 s |
| `section_13_1_at_level_9_the_two_lifts_of_one_crossing_over_the_frobenius_and_the_formal_isomorphism_between_them.py` | Proposition 13.1.115 | 21 s |
| `section_13_1_at_level_9_the_first_two_coefficients_of_the_formal_isomorphism_in_closed_form_and_the_lines_of_the_two_letters.py` | Proposition 13.1.115 | 5 s |
| `section_13_1_at_level_9_the_formal_isomorphism_is_integral_in_u_over_pi_and_the_position_of_the_second_lift_at_the_leg.py` | Proposition 13.1.115 | 30 s |
| `section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root.py` | helper module | imported by `section_13_1_the_rings_z_zeta_28_and_z_zeta_36_their_places_over_2_the_letters_and_the_2_adic_roots.py`, `section_13_1_every_identity_of_the_gluing_for_one_level_one_letter_and_one_lift_in_every_walk.py`, `section_13_1_where_the_route_stops_for_the_letter_5_when_its_own_crossing_is_used_with_the_frobenius.py`, `section_13_1_at_level_9_the_two_lifts_of_one_crossing_over_the_frobenius_and_the_formal_isomorphism_between_them.py`, `section_13_1_at_level_9_the_first_two_coefficients_of_the_formal_isomorphism_in_closed_form_and_the_lines_of_the_two_letters.py`, `section_13_1_at_level_9_the_formal_isomorphism_is_integral_in_u_over_pi_and_the_position_of_the_second_lift_at_the_leg.py`, `section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py`, `section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py` |
| `section_13_1_remark_13_1_72_the_phi_squared_identity_at_level_seven_with_the_legs_as_symbols.py` | Remark 13.1.72 | 52 s |
| `section_13_1_level_fourteen_the_letter_three_proposition_13_1_59_and_the_eight_matrices.py` | Proposition 13.1.59 at level 14 (the paragraph after Remark 13.1.85) | 2.1 min |
| `section_13_1_level_fourteen_the_letter_five_the_inverse_twist_and_the_phi_squared_identity.py` | Propositions 13.1.68 to 13.1.71 and Remark 13.1.72 at level 14 | 4.4 min |
| `section_13_1_library_the_field_q_zeta_28_with_a_square_root_of_minus_231_and_laurent_matrices.py` | helper module | imported by `section_13_1_remark_13_1_72_the_phi_squared_identity_at_level_seven_with_the_legs_as_symbols.py`, `section_13_1_level_fourteen_the_letter_three_proposition_13_1_59_and_the_eight_matrices.py`, `section_13_1_level_fourteen_the_letter_five_the_inverse_twist_and_the_phi_squared_identity.py` |
| `section_13_1_library_the_two_places_of_q_zeta_28_over_2_and_the_valuation_there.py` | helper module | imported by `section_13_1_level_fourteen_the_letter_three_proposition_13_1_59_and_the_eight_matrices.py`, `section_13_1_level_fourteen_the_letter_five_the_inverse_twist_and_the_phi_squared_identity.py` |
| `section_13_1_lemma_13_1_105b_the_order_identities_of_the_cover_and_of_the_neighbourhoods_for_one_to_six_factors.py` | Lemma 13.1.105b(ii) and (iii) | 3.8 min |
| `section_13_1_lemma_13_1_109b_a_cover_is_recovered_from_the_algebra_of_its_functions_over_a_ring_without_idempotents.py` | Lemma 13.1.109b | under 1 s |
| `section_13_1_propositions_13_1_115l_and_13_1_115m_the_two_columns_of_the_formal_isomorphism_between_the_family_and_a_second_lift.py` | Propositions 13.1.115l and 13.1.115m | level 14 34 s; level 18 23 s; level 7 34 s; level 9 23 s |
| `section_13_1_proposition_13_1_115l_bounded_lifts_of_the_form_family_times_an_integral_matrix_and_the_two_unipotent_directions.py` | Proposition 13.1.115l; Lemma 13.1.115b(iii), Proposition 13.1.115g | level 14 62 s; level 18 47 s; level 7 63 s; level 9 47 s |
| `section_13_1_theorem_13_1_119_the_open_cells_of_two_alpha_are_isomorphic_by_an_explicit_digit_map.py` | Lemma 13.1.116, Theorems 13.1.119 and 13.1.122 | 104 s |
| `section_13_1_proposition_13_1_117_the_two_points_of_the_open_cell_of_two_alpha_to_fourth_order.py` | Proposition 13.1.117 | under 1 s |
| `section_13_1_library_witt_vectors_with_i_over_any_finite_field_of_characteristic_two.py` | helper module | under 1 s (run); imported by `section_13_1_theorem_13_1_119_the_open_cells_of_two_alpha_are_isomorphic_by_an_explicit_digit_map.py` |
| `section_13_1_library_witt_vectors_with_i_over_the_field_of_eight_elements.py` | helper module | under 1 s (run); imported by `section_13_1_proposition_13_1_117_the_two_points_of_the_open_cell_of_two_alpha_to_fourth_order.py` |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_the_parity_lemma_and_the_hankel_determinant.py` | Lemma 13.1.55t and the determinant in Theorem 13.1.55u | 3 s |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_the_fixed_vectors_of_degree_two_in_a_box.py` | Theorem 13.1.55u, the case of degree two | box 1 1 2 s; box 2 1 3.3 min |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_the_two_leg_step_for_degree_two_in_boxes.py` | Theorem 13.1.55u, the step that uses both legs | five boxes 6 s; three boxes under 1 s |
| `section_13_1_on_o_plus_o1_the_fixed_vector_of_degree_three_over_f2.py` | Theorem 13.1.55zg over F2 | under 1 s |
| `section_13_1_on_o_plus_o1_the_fixed_vector_of_degree_two_over_q.py` | None: Theorem 13.1.55zg over Q is proved by hand; the run did not end | stopped at 10 min (recorded) |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_second_program_the_fixed_vectors_of_degree_one_and_two.py` | Theorem 13.1.55u | 48 s |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_the_identities_and_one_pair_followed_through.py` | Proposition 13.1.55zc(d), Theorem 13.1.55zg, Lemma 13.1.55s, Corollary 13.1.55w | 1 s |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_the_exchanged_residue_is_never_square_zero.py` | The consequence of Corollary 13.1.55w(a) that over F2 a square-zero exchanged residue forces separated legs | under 1 s |
| `section_13_1_over_f2_the_pairs_with_legs_not_separated_no_other_m_in_a_box.py` | Proposition 13.1.55p(b), Theorem 13.1.55v | under 1 s |

### Section 13.2, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_2_lemma_13_2_73_the_tower_of_closed_discs_and_the_normalized_traces.py` | Lemma 13.2.73, Remark 13.2.77 | 4 s |
| `section_13_2_propositions_13_2_78_and_13_2_79_the_chart_of_the_local_model_and_the_framings_of_the_tube.py` | Propositions 13.2.78 and 13.2.79 | under 1 s |
| `section_13_2_theorem_13_2_82_the_identities_of_the_tube_and_of_the_correspondence.py` | Lemma 13.2.81, Theorem 13.2.82 | under 1 s |
| `section_13_2_proposition_13_2_84_the_identities_of_the_period_map.py` | Proposition 13.2.84 | 2 s |
| `section_13_2_theorems_13_2_88_and_13_2_89_the_identities_of_the_two_legged_normal_form_and_correspondence.py` | Proposition 13.2.87, Theorems 13.2.88 and 13.2.89 | 1 s |
| `section_13_2_proposition_13_2_91_the_identities_of_the_comparison_with_levins_model.py` | Proposition 13.2.91 | under 1 s |
| `section_13_2_propositions_13_2_93_to_13_2_96_the_identities_of_the_chart_for_slopes_above_one.py` | Lemma 13.2.93, Propositions 13.2.94 and 13.2.96 | 1 s |
| `section_13_2_theorem_13_2_109_the_identities_of_the_standard_trivialization_and_of_the_split_lattices.py` | Theorem 13.2.109 | under 1 s |
| `section_13_2_proposition_13_2_110_a_constant_matrix_carries_the_framed_family_of_the_letter_3_to_the_letter_5_at_level_7.py` | Proposition 13.2.110 | 2 s |
| `section_13_2_theorems_13_2_115_and_13_2_122_the_matrix_identities_of_the_one_leg_diagram_bounded_by_one_coroot.py` | Propositions 13.2.112 and 13.2.114, Theorem 13.2.115, Lemma 13.2.120, Theorem 13.2.122, Remark 13.2.125 | under 1 s |
| `section_13_2_propositions_13_2_113_and_13_2_114_the_stable_lattices_at_level_9_are_the_split_ones_and_the_open_cell_is_one_orbit.py` | Propositions 13.2.113 and 13.2.114 | 50 s |
| `section_13_2_proposition_13_2_112_the_crossings_at_levels_9_and_18_satisfy_the_hypotheses_of_lemma_13_1_111_and_split_over_o2.py` | Proposition 13.2.112 | 11 s |
| `section_13_2_the_coweights_n_alpha_the_bounded_lattices_are_split_at_the_split_framing_object_and_form_families_at_the_others.py` | Propositions 13.2.128(iv) and 13.2.137 | 2.1 min |
| `section_13_2_the_coweights_n_alpha_the_matrix_identities_of_the_diagram_for_a_general_bound_element.py` | The setting for 13.2.126 to 13.2.139 | 1 s |
| `section_13_2_the_coweights_n_alpha_the_schubert_variety_and_its_cells_counted_over_f2_and_f4.py` | Proposition 13.2.126 | 22 s |
| `section_13_2_the_coweights_n_alpha_the_cells_are_the_orbits_of_the_jet_group_of_order_2n_and_the_order_is_sharp.py` | Lemma 13.2.127 | 55 s |
| `section_13_2_library_the_finite_chain_rings_of_witt_vectors_with_i_and_the_hermite_forms.py` | helper module | imported by `section_13_2_the_coweights_n_alpha_the_bounded_lattices_are_split_at_the_split_framing_object_and_form_families_at_the_others.py`, `section_13_2_the_coweights_n_alpha_the_schubert_variety_and_its_cells_counted_over_f2_and_f4.py`, `section_13_2_the_coweights_n_alpha_the_cells_are_the_orbits_of_the_jet_group_of_order_2n_and_the_order_is_sharp.py` |
| `section_13_2_the_coweights_n_alpha_for_which_numbers_of_legs_an_nth_root_of_sigma_2_exists.py` | Proposition 13.2.135(v) | under 1 s |
| `section_13_2_the_coweights_n_alpha_second_program_the_cells_counted_by_lines_and_the_stable_lattices_by_both_inclusions.py` | Proposition 13.2.126, Lemma 13.2.127, Propositions 13.2.128 and 13.2.137 | 2.0 min |
| `section_13_2_the_twisted_period_the_identities_of_the_text_first_version.py` | None: superseded by the next program; its run did not end | more than 10 min (recorded) |
| `section_13_2_the_twisted_period_the_identities_of_the_text_and_the_lubin_tate_series.py` | The setting for 13.2.111a to 13.2.111m, 13.2.111b, 13.2.111e, 13.2.111k and 13.2.111l | 7 s |
| `section_13_2_the_twisted_period_second_program_the_lubin_tate_series_and_the_powers_of_pi.py` | 13.2.111e, 13.2.111l(ii) | 9 s |
| `section_13_2_a_translation_minus_the_identity_on_the_functions_of_a_closed_disc.py` | Lemma 13.2.48a | under 1 s |
| `section_13_2_slopes_above_one_the_constants_of_the_proof_for_every_prime.py` | Lemmas 13.2.95a and 13.2.95b, Proposition 13.2.95c | under 1 s |
| `section_13_2_the_lubin_tate_group_the_lift_the_product_formula_and_the_formal_group.py` | For the Lubin-Tate group: the lift, the product formula and the formal group | under 1 s |
| `section_13_2_the_translate_of_an_inverse_and_the_coinvariants_of_an_induced_module.py` | Propositions 13.2.48b(iii) and 13.2.48c | 2 s |
| `section_13_2_slopes_above_one_second_program_the_constants_at_3_the_difference_identity_and_the_lift.py` | Lemmas 13.2.95a, 13.2.95b and 13.2.48a, Proposition 13.2.95c, and the lift for the Lubin-Tate group | under 1 s |

### Section 13.4, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_4_proposition_13_4_50_the_matrix_omega_at_17_31_41_and_43_is_invertible_without_logarithms.py` | Proposition 13.4.50 | 53 s |
| `section_13_4_proposition_13_4_51_and_lemma_13_4_52_the_sufficiency_at_68_the_orders_and_the_orbits_at_84.py` | Proposition 13.4.51, Lemma 13.4.52 | under 1 s |
| `section_13_4_lemmas_13_4_46_and_13_4_55_the_shortest_relations_at_97_and_199_the_short_divisors_and_the_nine_sign_data.py` | Lemma 13.4.46 (part C), Lemma 13.4.55 (part D) | 4 s |
| `section_13_4_proposition_13_4_43_the_sign_data_whose_signed_sums_split_over_the_classes_and_the_closing_pairs_they_give.py` | Proposition 13.4.43 | 27 s |
| `section_13_4_lemma_13_4_42_the_values_of_the_trace_on_the_closing_pairs_and_the_degree_bound_on_a_relation.py` | Lemma 13.4.42; the table after Proposition 13.4.43 | 26 s |
| `section_13_4_proposition_13_4_43_the_companion_identity_for_the_tail_gc_and_the_words_at_20_and_60.py` | Proposition 13.4.43, Lemma 13.4.56 | under 1 s |
| `section_13_4_lemma_13_4_56_the_case_counts_of_the_rules_counted_from_their_wording.py` | Lemma 13.4.56 | 2 s |
| `section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime.py` | helper module | imported by `section_13_4_proposition_13_4_50_the_matrix_omega_at_17_31_41_and_43_is_invertible_without_logarithms.py`, `section_13_4_proposition_13_4_51_and_lemma_13_4_52_the_sufficiency_at_68_the_orders_and_the_orbits_at_84.py`, `section_13_4_proposition_13_4_43_the_sign_data_whose_signed_sums_split_over_the_classes_and_the_closing_pairs_they_give.py`, `section_13_4_lemma_13_4_42_the_values_of_the_trace_on_the_closing_pairs_and_the_degree_bound_on_a_relation.py`, `section_13_4_proposition_13_4_43_the_companion_identity_for_the_tail_gc_and_the_words_at_20_and_60.py`, `section_13_4_library_the_relations_among_the_binomials_as_an_ideal.py` |
| `section_13_4_library_the_relations_among_the_binomials_as_an_ideal.py` | helper module | imported by `section_13_4_proposition_13_4_50_the_matrix_omega_at_17_31_41_and_43_is_invertible_without_logarithms.py` |
| `section_13_4_proposition_13_4_45_the_shortest_relations_at_97_and_199_from_the_definitions.py` | Proposition 13.4.45 | 2 s |
| `section_13_4_proposition_13_4_45_every_subset_of_the_classes_at_the_primes_up_to_43.py` | Proposition 13.4.45 | 39 s |
| `section_13_4_proposition_13_4_45_at_97_the_six_relations_as_norms_to_the_field_of_eight_elements.py` | Proposition 13.4.45 | under 1 s |
| `section_13_4_proposition_13_4_45_the_module_of_relations_at_the_odd_primes_in_a_range.py` | The paragraph after Proposition 13.4.45 on the 124 odd primes below 700 | 3-to-400 78 s; 400-to-700 10.4 min |
| `section_13_4_proposition_13_4_45_the_module_of_relations_at_given_primes.py` | The paragraph after Proposition 13.4.45, at 433, 617 and 881 | 73 s |
| `section_13_4_library_the_relations_over_the_galois_rings_first_version.py` | helper module | imported by `section_13_4_proposition_13_4_45_every_subset_of_the_classes_at_the_primes_up_to_43.py` |
| `section_13_4_library_the_relations_over_the_galois_rings_with_discrete_logarithms.py` | helper module | imported by `section_13_4_proposition_13_4_45_the_module_of_relations_at_the_odd_primes_in_a_range.py` |
| `section_13_4_library_the_relations_over_the_galois_rings_with_lifted_logarithms.py` | helper module | imported by `section_13_4_proposition_13_4_45_the_module_of_relations_at_given_primes.py` |
| `section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.py` | Propositions 13.4.45c and 13.4.45e(a) | 3-700 under 1 s; 4000-12000 23 s; 700-4000 2 s |
| `section_13_4_proposition_13_4_45c_at_1051_the_relation_of_105_classes_checked_two_other_ways.py` | Proposition 13.4.45c; the table of Proposition 13.4.45e | under 1 s |
| `section_13_4_proposition_13_4_45c_at_1051_the_module_of_relations_and_the_shortest_length.py` | Proposition 13.4.45c | 1 s |
| `section_13_4_proposition_13_4_37_the_orbits_of_the_closing_pairs_the_invariant_rho_and_the_family_v.py` | Proposition 13.4.37(ii), the totals (the paragraph after Proposition 13.4.45g) | 7.9 min |
| `section_13_4_proposition_13_4_45e_the_families_of_subgroups_counted_below_12000.py` | The paragraph on the families of subgroups after Proposition 13.4.45e | 4 s |
| `section_13_4_proposition_13_4_45g_the_least_degree_of_the_equations_in_the_six_bits.py` | Proposition 13.4.45g and the paragraph after it | 23 s |
| `section_13_4_proposition_13_4_45e_the_eleven_primes_below_12000_checked_with_sets_of_exponents.py` | Proposition 13.4.45e(a) | 40 s |
| `section_13_4_proposition_13_4_45g_second_program_the_degree_two_statement_and_the_lucas_certificate_printed.py` | Proposition 13.4.45g; the certificate of Proposition 13.4.45c | 12 s |
| `section_13_4_propositions_13_4_45b_and_13_4_45e_the_part_of_the_module_of_relations_at_the_small_primes.py` | Propositions 13.4.45b and 13.4.45e(b) | 1100-1700 15 s; 120-1100 7 s; 3-120 under 1 s |
| `section_13_4_proposition_13_4_45b_at_821_the_relations_of_205_classes_and_the_module_of_relations.py` | Proposition 13.4.45b; the table of Proposition 13.4.45e | 2 s |
| `section_13_4_proposition_13_4_45b_lucas_certificates_for_the_two_large_factors_of_2_410_minus_1.py` | Proposition 13.4.45b | 3 s |
| `section_13_4_proposition_13_4_45e_the_relations_at_1297_1381_and_1607_checked_with_sets_of_exponents.py` | The table of Proposition 13.4.45e | under 1 s |
| `section_13_4_proposition_13_4_45e_the_whole_module_of_relations_at_the_sixteen_primes_from_701_to_811.py` | Proposition 13.4.45e(c) | 5.0 min |
| `section_13_4_proposition_13_4_45e_at_719_gamma_1_generates_the_multiplicative_group.py` | Proposition 13.4.45e(c), at 719 | 8 s |
| `section_13_4_proposition_13_4_45e_the_order_of_gamma_1_at_821_and_lucas_certificates.py` | Proposition 13.4.45e, the certificates at 821 and 1051 | 4 s |
| `section_13_4_proposition_13_4_45e_lucas_certificates_for_the_large_factors_from_701_to_811.py` | Proposition 13.4.45e, the certificates in (c) | 3.6 min |
| `section_13_4_proposition_13_4_45e_the_lucas_certificates_checked_with_products.py` | Proposition 13.4.45e, the certificates | 42 s |
| `section_13_4_proposition_13_4_45g_the_degree_two_statement_against_random_subsets_of_the_affine_hull.py` | The paragraph after Proposition 13.4.45g | 10 s |
| `section_13_4_propositions_13_4_45k_to_13_4_45p_the_identities_checked_as_polynomial_identities.py` | Propositions 13.4.45k and 13.4.45l and the closed forms before Proposition 13.4.45p | 2 s |
| `section_13_4_propositions_13_4_45h_and_13_4_45p_the_five_levels_which_moduli_decide_closing.py` | Propositions 13.4.45h and 13.4.45p | 3.1 min |
| `section_13_4_proposition_13_4_45p_the_moment_systems_in_the_signed_classes.py` | Proposition 13.4.45p | at 29 and 31 2.1 min; without arguments 31 s |
| `section_13_4_proposition_13_4_45p_the_equations_in_the_six_signs_on_every_placement.py` | The equations in the six signs after Proposition 13.4.45p | 16 s |
| `section_13_4_proposition_13_4_45h_every_modulus_at_once_by_the_gcd_of_the_differences.py` | Proposition 13.4.45h | 22 s |
| `section_13_4_the_octave_product_on_the_hexagon_every_partition_and_the_steps_of_the_hand_proof.py` | Lemma 13.4.43c, Theorem 13.4.43d | 4 s |
| `section_13_4_the_octave_product_the_closing_pairs_at_the_five_primes_by_conjugates_with_tail_and_branch.py` | Proposition 13.4.43f, and the closing pairs at the five primes by conjugates, with tail and branch | 20 s |
| `section_13_4_the_octave_product_level_68_the_field_of_sixteen_elements_and_the_eight_multisets.py` | Necessity at the level 68: the field of sixteen elements and the eight multisets | 1 s |
| `section_13_4_the_octave_product_the_values_31_33_63_and_65_the_admissible_multisets_and_every_pair_on_them.py` | The values 31, 33, 63 and 65: the admissible multisets and every pair on them | 2.0 min |
| `section_13_4_the_octave_product_the_levels_36_60_and_84_every_pair_on_unit_classes_at_9_15_and_21.py` | The computation at 36, 60 and 84 after Proposition 13.4.43i | 19 s |
| `section_13_4_the_octave_product_the_words_at_36_60_and_84_from_the_matrices_screened_and_decided_exactly.py` | The computation at 36, 60 and 84 after Proposition 13.4.43i | 6 s |
| `section_13_4_the_octave_product_level_20_the_two_equations_on_two_blocks_of_three_and_the_count_298.py` | Proposition 13.4.43h(iii) | under 1 s |
| `section_13_4_the_octave_product_level_20_every_formula_of_the_hand_solution_on_the_three_arrangements.py` | Proposition 13.4.43i | under 1 s |
| `section_13_4_the_octave_product_second_program_against_the_free_trace_on_all_203_divisions.py` | Lemma 13.4.43c, Theorem 13.4.43d | 3 s |
| `section_13_4_the_octave_product_second_program_the_pairs_at_17_31_33_63_and_65_by_parity_classes_and_squaring.py` | The pairs at 17, 31, 33, 63 and 65, by parity classes and squaring | at 31 33 63 and 65 48 s; at 5 and 17 under 1 s; at 7 11 and 13 1 s |
| `section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_from_the_matrices.py` | The counts at 20 and 68 | level 20 43 s; level 68 6.5 min |
| `section_13_4_the_octave_product_second_program_the_arrangements_at_5_9_and_15_and_the_steps_at_31_and_65.py` | Propositions 13.4.43g to 13.4.43i, and the steps at 31 and 65 | 7 s |
| `section_13_4_the_octave_product_second_program_every_six_tuple_at_one_level_with_a_fast_exact_stage.py` | The counts at 20 and 132 | level 132 4.0 min; level 20 2 s |
| `section_13_4_proposition_13_4_45g_which_sets_of_points_of_f2_6_are_cut_out_in_degree_two.py` | Proposition 13.4.45g and the paragraph after it | 14 s |
| `section_13_4_the_octave_product_the_steps_of_the_derivations_at_60_36_and_20.py` | Propositions 13.4.43g to 13.4.43i | under 1 s |

### Section 13.5, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_5_theorem_13_5_1_at_every_odd_level_the_torus_twist_restricts_to_the_twist_of_the_division.py` | Theorem 13.5.1 | 1 s |
| `section_13_5_theorem_13_5_1_the_exponent_classes_and_the_restrictions_of_the_torus_twist_at_levels_7_9_14_18.py` | Theorem 13.5.1 | 30 s |
| `section_13_5_lemmas_13_5_2_to_13_5_4_the_twists_over_psi_p_that_commute_with_the_torus_twist_as_a_finite_linear_system.py` | Lemmas 13.5.2 to 13.5.4 | 7 s |
| `section_13_5_library_the_cyclotomic_fields_and_the_laurent_ring_of_the_torus.py` | helper module | imported by `section_13_5_theorem_13_5_1_at_every_odd_level_the_torus_twist_restricts_to_the_twist_of_the_division.py`, `section_13_5_theorem_13_5_1_the_exponent_classes_and_the_restrictions_of_the_torus_twist_at_levels_7_9_14_18.py`, `section_13_5_lemmas_13_5_2_to_13_5_4_the_twists_over_psi_p_that_commute_with_the_torus_twist_as_a_finite_linear_system.py` |

### Section 13.6, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_6_theorem_13_6_5_the_mirror_quotient_joins_the_levels_seven_and_nine_over_two.py` | Proposition 13.6.2, Theorem 13.6.5, Proposition 13.6.7 | 5 s |
| `section_13_6_propositions_13_6_6_to_13_6_9_the_labellings_the_pairs_of_levels_and_the_third_turn_as_an_elementary_modification.py` | Propositions 13.6.6, 13.6.8 and 13.6.9; the facts that join the two levels | under 1 s |
| `section_13_6_theorem_13_6_16_the_third_turns_on_lines_and_the_split_lift_on_the_perfected_torus.py` | Lemma 13.6.10, Theorem 13.6.16 | 11.7 min |
| `section_13_6_theorem_13_6_5_the_mirror_quotient_identity_and_its_census_at_the_prime_2.py` | The census of the mirror quotient after Proposition 13.6.9, for Theorem 13.6.5 | without arguments 3 s; to-511 20 s |
| `section_13_6_theorem_13_6_5_the_same_census_at_the_odd_primes.py` | The census at the odd primes after Proposition 13.6.9, for Theorem 13.6.5 | 14 s |
| `section_13_6_lemma_13_6_18_the_commuting_twists_over_a_second_frobenius_and_the_two_levels_as_disjoint_subschemes.py` | Lemma 13.6.18, Theorem 13.6.19 | 11 s |
| `section_13_6_lemma_13_6_18_the_commuting_twists_for_all_sixteen_third_turn_matrices.py` | Lemma 13.6.18 | 82 s |

### Section 13.7, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_7_theorem_13_7_7_the_degrees_of_the_levels_the_frobenius_loci_and_the_predictions.py` | Theorem 13.7.7, Proposition 13.7.16 | under 1 s |
| `section_13_7_theorems_13_7_10_and_13_7_12_the_fibres_at_the_levels_7_and_9_against_the_published_matrices.py` | Theorems 13.7.10 and 13.7.12; Proposition 13.9.6(iv) (13.7, 13.9) | 2.3 min |
| `section_13_7_theorem_13_7_14_the_least_displacement_at_the_levels_5_to_21_and_the_two_counts_to_99.py` | Theorem 13.7.14, Proposition 13.7.16(iv) | 2 s |

### Section 13.9, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_9_the_data_of_definition_d_at_the_level_points.py` | The finite identities of Section 13.9 | 12 s |
| `section_13_9_library_exact_arithmetic_in_q_zeta_4n_and_a_quadratic_extension.py` | helper module | imported by `section_13_9_the_data_of_definition_d_at_the_level_points.py` |

### Section 13.10, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_10_the_trace_of_the_step_at_several_levels_and_whether_it_is_rational.py` | The paragraph on hypothesis (H3) before Lemma 13.10.1 | 5 s |
| `section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py` | Lemma 13.10.3, Theorem 13.10.13 and the cases computed (module of the program of the trace) | level 03 exponent 05 degree 1 under 1 s; level 03 exponent 05 degree minus 1 under 1 s; level 07 exponent 03 degree 2 1 s; level 07 exponent 05 degree minus 2 1 s; level 07 exponent 09 degree 1 1 s; level 07 exponent 13 no degree under 1 s; level 09 exponent 05 degree minus 1 1 s; level 11 exponent 07 degree 3 7 s; level 11 exponent 07 degree minus 7 momenta 1 to 5 6 s; level 11 exponent 101 degree 1 3 s; level 11 exponent 227 degree 3 7 s; level 13 exponent 07 degree minus 1 5 s; level 15 exponent 17 degree 1 4 s; level 17 exponent 03 degree minus 2 15 s; level 31 exponent 03 degree minus 6 momenta 1 to 3 21 s |
| `section_13_10_library_the_ring_z_zeta_4n_exactly_and_modulo_a_power_of_two.py` | helper module | imported by `section_13_10_the_trace_of_the_step_at_several_levels_and_whether_it_is_rational.py`, `section_13_10_theorem_13_10_13_the_family_of_a_degree_at_one_admissible_level.py` |

### Section 13.11, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_11_the_hermitian_form_where_the_leg_moves_the_level_points_the_four_equations_and_two_examples.py` | Lemma 13.11.1, Propositions 13.11.2 and 13.11.15 | without arguments 60 s; pilot 9 s |
| `section_13_11_the_hermitian_form_where_the_leg_moves_the_lift_with_the_conjugate_pair_of_legs_and_the_unit_legs.py` | Propositions 13.11.15(v) and 13.11.17 | 54 s |
| `section_13_11_the_hermitian_form_where_the_leg_moves_the_truncations_of_the_infinite_product_for_one_leg.py` | Proposition 13.11.10, Example 13.11.12 | under 1 s |
| `section_13_11_library_the_field_q_zeta_4n_with_a_square_root_and_its_involution.py` | helper module | imported by `section_13_11_the_hermitian_form_where_the_leg_moves_the_level_points_the_four_equations_and_two_examples.py`, `section_13_11_the_hermitian_form_where_the_leg_moves_the_lift_with_the_conjugate_pair_of_legs_and_the_unit_legs.py` |
| `section_13_11_the_hermitian_form_where_the_leg_moves_second_program_the_product_of_the_conjugates_at_every_leg_of_the_level_frames.py` | Proposition 13.11.15(v) | under 1 s |
| `section_13_11_the_kept_forms_over_the_series_ring_at_level_9.py` | Proposition 13.11.17e(ii) and (iii) | to order 2 52 s; to order 8 9.1 min |
| `section_13_11_the_involution_at_the_levels_7_and_9.py` | Proposition 13.11.17f | under 1 s |
| `section_13_11_both_orientations_keep_the_torus_form_at_the_level.py` | Proposition 13.11.17b, at the level | 2.3 min |
| `section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic.py` | helper module | imported by `section_13_11_the_kept_forms_over_the_series_ring_at_level_9.py`, `section_13_11_both_orientations_keep_the_torus_form_at_the_level.py`, `section_13_11_the_involution_exchanges_the_two_orientations.py`, `section_13_11_library_the_level_model_and_its_products_with_the_involutions.py` |
| `section_13_11_the_two_orientations_and_their_mixtures_at_the_four_pairs.py` | Theorem 13.11.17i(ii), Corollary 13.11.17j, Propositions 13.11.17l and 13.11.17n | 4.2 min |
| `section_13_11_the_split_twists_indexed_by_idempotents.py` | Theorems 13.11.17i, 13.11.17m and 13.11.17u | 39 s |
| `section_13_11_library_the_level_model_and_its_products_with_the_involutions.py` | helper module | imported by `section_13_11_the_two_orientations_and_their_mixtures_at_the_four_pairs.py`, `section_13_11_the_split_twists_indexed_by_idempotents.py` |

### Section 13.12, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_13_12_a_base_over_the_integers_the_solutions_of_bounded_degree_of_the_cocycle_identity_on_the_torus.py` | Theorem 13.12.8, Corollary 13.12.9 (the enumerations) | 32 s |
| `section_13_12_a_base_over_the_integers_the_two_sided_formal_solutions_and_two_other_matrices_on_the_torus.py` | Propositions 13.12.11(iv) and 13.12.15 (the enumerations) | 38 s |
| `section_13_12_a_base_over_the_integers_commuting_twists_with_a_leg_over_an_odd_prime_at_the_levels_7_and_9.py` | Proposition 13.12.12(i), (iii) and (iv) | 6 s |
| `section_13_12_a_base_over_the_integers_unitary_commuting_twists_with_a_leg_over_an_odd_prime_at_the_levels_7_and_9.py` | Proposition 13.12.12 | 4 s |
| `section_13_12_a_base_over_the_integers_the_two_sided_formal_solutions_for_the_exponents_and_units_of_the_walk.py` | Proposition 13.12.11(iv) (the enumerations) | 13 s |
| `section_13_12_a_base_over_the_integers_one_endomorphism_of_the_line_that_lifts_the_frobenius_at_two_primes.py` | Proposition 13.12.13(iv) | under 1 s |
| `section_13_12_a_base_over_the_integers_second_program_the_cocycle_identity_for_the_walk.py` | Theorem 13.12.8, Corollary 13.12.10 | 6 s |
| `section_13_12_a_base_over_the_integers_the_positions_of_the_leg_on_the_frame_of_the_perfection_of_f_p_a.py` | Proposition 13.12.13(iv) | under 1 s |
| `section_13_12_the_cycles_of_doubling_at_the_levels_7_and_9.py` | The paragraphs before Lemma 13.12.15a on the classes of the units and the cycles of doubling | under 1 s |

### Section 14.4, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_14_4_the_systems_of_weights_that_write_the_count_weights_to_40.py` | None: the enumeration of Corollary 14.4e to the weight 40, which did not end; the next program makes it to 20 | stopped at 180 s (recorded) |
| `section_14_4_the_systems_of_weights_that_write_the_count_weights_to_20.py` | Corollary 14.4e, on the 424,995 systems of one to four weights at most 20 | 40 s |
| `section_14_4_the_places_a_count_needs_are_the_powers_of_two.py` | Theorem 14.4b and Corollary 14.4c, with every bound 1 | under 1 s |
| `section_14_4_the_places_a_count_needs_with_a_multiplicity_or_a_sign.py` | Theorem 14.4b with one bound d, and Remark 14.4d | 2 s |
| `section_14_4_the_places_of_a_count_with_a_bound_for_each_weight.py` | Definition 14.4a, Theorem 14.4b and Corollary 14.4c, with a bound for each weight | 3 s |
| `section_14_4_the_places_of_a_count_second_program_with_the_numerals_built_explicitly.py` | Definition 14.4a, Theorem 14.4b and Remark 14.4d, by a second program | 11 s |
| `section_14_4_the_sevenths_are_a_field_with_one_element_in_the_register_of_six_places.py` | Definitions 14.4g and 14.4h, Theorem 14.4i, Theorem 14.4j by the survey at one to eight places, Remark 14.4l | under 1 s |
| `section_14_4_the_least_places_with_a_field_with_one_element_by_base.py` | Remark 14.4k for the bases 2 to 12; its entry for base ten is Theorem 14.4j; the case of eighteen places in Remark 14.4l | under 1 s |
| `section_14_4_the_sevenths_are_a_field_with_one_element_second_program.py` | Definitions 14.4g and 14.4h, Theorems 14.4i and 14.4j, Remarks 14.4k and 14.4l, by a second program | 2 s |

### Section 14.8, version 9

| Program | Statements checked | Runtime |
|---|---|---|
| `section_14_8_a_stroke_without_a_crossing_on_the_torus_that_fails_u_prime.py` | The paragraph on P5 after Proposition F3 | 2 s |
| `section_14_8_the_premises_left_out_with_the_polygon_admitted.py` | The row of the table of the chain on one closure and nothing else | 12 s |
| `section_14_8_every_drawing_in_one_stroke_under_u_prime_has_a_torus_embedding_without_a_crossing.py` | Proposition F3(b), second engine | 118 s |
| `section_14_8_the_alternation_in_place_of_u_prime_and_the_shape_of_the_least_figures_without_s.py` | The paragraph after Proposition F1 | under 1 s |
| `section_14_8_the_one_stroke_with_every_switch_open_alternates_arcs_and_chords_and_what_that_adds.py` | Proposition F1 and the two paragraphs after it; link 22 | 31 s |
| `section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle.py` | Propositions F2 and F3(a) | 3.4 min |
| `section_14_8_tests_of_the_three_results_as_premises_of_theorem_2_27.py` | Proposition F3(b); the table of the eighteen classes | 2 s |
| `section_14_8_the_parts_read_from_the_graph_a_torus_premise_and_one_segment_removed.py` | Proposition F2(b) and (c); the table of the eighteen classes; the two differences between A and B | 6.5 min |
| `section_14_8_the_readings_of_the_graph_on_twelve_fifteen_and_eighteen_marks.py` | The paragraph on the two differences between A and B, beyond nine marks | 18 s |
| `section_14_8_the_torus_drawings_on_which_the_open_stroke_crosses_at_no_mark_data.py` | Section 14.8.4, the two embeddings and their positions | 2 s |
| `section_14_8_draw_the_two_torus_drawings.py` | Section 14.8.4, the two figures | 16 s |
| `section_14_8_library_the_drawings_of_definitions_2_1_and_2_2_on_a_second_engine.py` | helper module | imported by `section_14_8_the_one_stroke_with_every_switch_open_alternates_arcs_and_chords_and_what_that_adds.py`, `section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle.py`, `section_14_8_tests_of_the_three_results_as_premises_of_theorem_2_27.py`, `section_14_8_the_parts_read_from_the_graph_a_torus_premise_and_one_segment_removed.py`, `section_14_8_the_readings_of_the_graph_on_twelve_fifteen_and_eighteen_marks.py`, `section_14_8_the_torus_drawings_on_which_the_open_stroke_crosses_at_no_mark_data.py`, `section_14_8_library_the_rotation_systems_the_faces_the_classes_and_the_flat_torus_coordinates.py` |
| `section_14_8_library_the_rotation_systems_the_faces_the_classes_and_the_flat_torus_coordinates.py` | helper module | imported by `section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle.py`, `section_14_8_tests_of_the_three_results_as_premises_of_theorem_2_27.py`, `section_14_8_the_parts_read_from_the_graph_a_torus_premise_and_one_segment_removed.py`, `section_14_8_the_torus_drawings_on_which_the_open_stroke_crosses_at_no_mark_data.py` |
| `section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.c` | Proposition F2 (C program, run by the program of the genus) | 86 to 87 s (inside the genus program) |
| `section_14_8_the_most_faces_with_one_segment_removed.c` | Proposition F2(b) (C program) | 8.3 min in one process (recorded 3.3 min in four processes, 11.7 min of cpu) |

### Listed apart: `the_two_orientations_the_leg_one_and_the_scalar_multiples/`

Three independent programs, in a folder named for what they check: that the involution exchanges the two orientations of the
lift; that at the leg 1 of the level 7 the twist from an exchanged idempotent is not the lifted twist; and the scalar
multiples of the twist of the walk against the bound by coroots. The text does not name them. The archive keeps every program
on whose output a statement of the paper, or its check, rests.

| Program | Statements checked | Runtime |
|---|---|---|
| `the_two_orientations_the_leg_one_and_the_scalar_multiples/section_13_12_the_scalar_multiples_of_the_twist_of_the_walk_and_the_coroot_bound.py` | The paragraph on the twists 3 Theta and x Theta after Theorem 13.12.15b | 2 s |
| `the_two_orientations_the_leg_one_and_the_scalar_multiples/section_13_11_the_involution_exchanges_the_two_orientations.py` | Corollary 13.11.17j, and the integer facts of Proposition 13.11.17f | 101 s |
| `the_two_orientations_the_leg_one_and_the_scalar_multiples/section_13_11_the_twist_from_an_exchanged_idempotent_is_not_the_lifted_twist_at_the_leg_one_at_level_7.py` | Proposition 13.11.17o(ii) | under 1 s |

## Long runs

The following runs were made once, in full, on the machine above, and were not repeated for this folder. The table gives
the recorded runtime of each and the sha256 of its recorded output; where a program reads that output, it is in `data/`.

| Program | Run | Recorded runtime | Recorded output (sha256) | Run here |
|---|---|---|---|---|
| `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | every level from 3 to 120 and the nine further levels | 21.3 min for the levels from 3 to 120 in four processes; 29.8 min for the nine further levels in three; in one process, about 80 min for the levels from 71 to 120 and 88 min for the nine further levels | 05dd4357312b661302ceab66dc79464b6b5d1bbba2558164cd0f97049c899436 (3 to 120) and 8e49431d1d622de87181982840d6a6cf4e5585268bb264ab5509753e93437762 (the nine further levels); the result files are in `data/appendix_a_2_first_program_results/` | the levels from 3 to 70 in four processes, 86 s |
| `appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c` | the six squares from 169 to 961, directly | 1,613 s | 6dd96cadc803980cdb4eff3f0de357ad407c725fcf79d17150d0022acc047b35 | the primes to 211, the prime powers, and the six squares by lifting, 9.1 min |
| `appendix_a_3_second_program_the_case_c_lifts.py` | parts G and E | 27 min 19 s and 28 min 10 s, 6 threads | e4014de946ef3fd0f75e20e95e7162a61495b1a600cba81256bd38f37165589d (G) and aec336176d6d22a519815b4dc33c57fcb10c17f6675ae10fda0479d7b2a66422 (E) | part C, 4 threads, 8 s |
| `appendix_a_4_the_lifts_that_satisfy_q.py` | the moduli of Table A.3 | 32 min 41 s, 4 threads | ef5f825cc190d6fd1a21835ef959d57aec3bc47483e8d084ffc0a8e387665a9e | its kernel from 9 to 289, 4 threads, 78 s |
| `appendix_a_4_the_prime_power_cases_flags_retested.py` | the moduli from 9 to 961 | the recorded run was stopped after 289; the moduli from 169 to 961 are in the next row | cbdf544b91894cdaed3f38ece6a034e31b7a9ac850e56f2ac9d4706296981297 | its kernel from 9 to 289, 5.7 min |
| `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py` | the moduli from 169 to 961; the program uses 14 threads | 11 min 13 s, 14 threads | 9d6ba975641dab1479719295f04227e08c2734f0f6b15dcbd8aaef6683e68f93 | the threaded kernel at 169 and 289, 4 threads, 2.0 min |
| `appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py` | the mode high, 289 to 961 | not run | none | the mode validate, 56 s |
| `appendix_a_5_every_word_at_143_and_182.py` | the levels 143 and 182, about 2.7 x 10^10 six-tuples | 5 min 48 s, 15 threads | cb2d231c0778892b4a4c3fbbd4dafc761ed2514d3b21b952961433fa358200ce | the controls and 182, 3 threads, 1.7 min |
| `appendix_a_5_the_component_pair_sieve.py` | the 34 pairs of components, the pair (25, 27) with 1,354,548,224 configurations | 141 min 19 s, 5 processes | ad74428a2d67156808709af4548f02300dc97623ada017bff5e3fb282930cb0a, `data/appendix_a_5_the_component_pair_sieve.out.txt` | the pairs (3, 5), (3, 7), (5, 7) and (7, 11), 11 s |
| `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py` | every single odd prime level | 23 min 59 s | c0fb9873e5e48617dbc7eebe64fdd5142d18645c72036b20d57612603672a942 | the controls (1) and (2) and the level 125, 17 s |
| `appendix_a_5_the_full_binary_condition_table.py` | the full table | 11 min 43 s, 5 processes | 0df07ed4874f38494a92bea1eb4be5847fc22c5eec7283a2210d45db5c211547, `data/appendix_a_5_the_full_binary_condition_table.out.txt` | control (2), the lists for a = 0 to 6, and the components 3 and 5, 3.1 min |
| `appendix_a_5_the_triple_join.py` | 2,077,214,720 configurations | 13 min 31 s, 6 processes | 671f1b72156e925daf0bb25f3ef900ce5e7608ff7ee138f60cc2cacca62735e9, `data/appendix_a_5_the_triple_join.out.txt` | the controls (1) and (2) and the pairs (5, 11) and (7, 11) at a = 0, 29 s |
| `appendix_a_5_three_odd_components_at_a_2.py` | the triples (3, 7, 11) and (5, 7, 11) | 68 min 29 s, 4 processes | 48194b5a0edc9aafc74c89c7182fee05ed038dd0f016f88f7c1d0c8cb8873379, `data/appendix_a_5_three_odd_components_at_a_2.out.txt` | the input check and one of the sixteen choices of characters at (3, 7, 11), 9 s |
| `appendix_a_5_the_odd_triple_5_7_9.py` | the triple (5, 7, 9) | 29 min 37 s | 9d61fa7dbbf6e6a80ad1188c23a6d6a039d2e37b6d37d449213c8429e45da863, `data/appendix_a_5_the_odd_triple_5_7_9.out.txt` | the parts A3 and B, 1 s |
| `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py` | the triples (3, 5, 11) and (3, 5, 13) | 17 min 5 s | fd36b3a6c05f7dbb3f4e5bac77be193094fc2869ab107a603928929f8b82b5db, `data/appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.out.txt` | the control, under 1 s |
| `appendix_a_5_every_word_at_the_54_levels.py` | the 44 levels from 125 to 294 of the 54 levels of Proposition A.5.6(i), 659,056,236,896 six-tuples | 250 min 14 s, 15 threads | 0f9d7a97e9efaef97d48c691edc11e0ec8b569e4b4253e48ca5cd91720b9eeef, `data/appendix_a_5_every_word_at_the_54_levels.out.txt` | the controls and the level 125 (10^10 six-tuples), 3 threads, 7.7 min |
| `appendix_a_5_every_word_at_listed_levels.py` | the ten levels 300, 308, 312, 315, 324, 330, 360, 390, 420 and 462 of the 54 levels, 165,545,552,896 six-tuples | not recorded; about 41 min with 8 threads and 110 min with 3, estimated from the rate measured at 300, about 2.5 x 10^7 six-tuples a second with 3 threads | 4a0175af9dcc8be379393d61acf5e9773bb56a98dcbe5b0479e95e6b01bcdb3f, `data/appendix_a_5_every_word_at_listed_levels.out.txt` | the controls with the level 126, 18 s; with the level 300, 146 s; 3 threads |
| `appendix_a_5_every_word_at_540_660_780_and_1260.py` | the four levels, with m2 < N/2 | 15 threads: 540 in 341.9 s in one start; 660, 780 and 1260 continued from their progress files, the last start taking 185.8 s with 8,215 of 12,800 chunks done before, 1,343.6 s with 2,236 of 18,432, and 5,207.3 s with 24,294 of 41,472 | 571002deba0c223f720b1a6536b225d61dbf4484873c12501c3928808186d99c, `data/appendix_a_5_every_word_at_540_660_780_and_1260.out.txt` | the controls and the level 126, 3 threads, 9 s |
| `appendix_a_5_second_program_the_twenty_levels.py` | the twenty levels, 282,254,049,280 six-tuples | 6 min 12 s, 8 threads | 97162966391f989fe4aec7ec50cfae9d7c9029b4144fc76c0095cdf7cb633c18 | the 82 controls from 3 to 84 and the level 150, 8 threads, 11 s |

Together the two programs of Proposition A.5.6(i) decide the 824,601,789,792 six-tuples with first entry 1 at the 54
levels, and none closes.

`appendix_a_5_second_program_the_component_pairs_kernel.c` decides one pair of components in one setting. Its recorded
runs covered the 33 pairs of components of Proposition A.5.5(ii) other than (25, 27): 62 timed runs over 31 of them, in
the settings U and L, 1,425 s in all; the pairs (27, 49) and (25, 49) in setting U only, since setting L adds no
condition at these components, about 7 and 15 min; and one more timed run, the pair (49, 81) of Proposition A.5.5(vi) in
setting U, 394 s, so that the timed runs number 63 and take 1,819 s. Compared with the recorded output of
`appendix_a_5_the_component_pair_sieve.py` for each choice of characters at the 33 pairs, its counts give 226 exact
comparisons and no disagreement. The pair (25, 27) rests on the full run of `appendix_a_5_the_component_pair_sieve.py`,
with its sampled cross-checks.

Unlike the long runs of version 7 above, the programs added in version 8 that take more than ten minutes here were run
in full for this folder, one process each: the first three below at once, and the fourth in the runs of the six programs
added last, described under What exit status 0 means:

| Program | Run | Recorded runtime | Runtime here |
|---|---|---|---|
| `section_2_9_lemma_2_23_the_fewest_crossings_on_nine_to_eighteen_marks_against_the_searches.py` | in full | 20.4 min | 20.0 min |
| `section_2_9_the_exchange_description_on_eighteen_marks.py` | in full | 18.0 min | 18.1 min |
| `section_2_9_exchanges_of_four_chords_at_the_ends_of_the_descents_on_eighteen_marks.py` | in full | 13.5 min | 13.4 min |
| `section_13_1_the_determinant_of_the_linear_system_is_delta_to_the_eighth.py` | in full | 7.5 min | 11.0 min |

The first of them was run again on 25 December 2026, after a comment in it was reworded, with up to three other programs
at once; its runtime here is that of the second run, and its output in `outputs/` is of that run.

## Independent second and third programs

Of the 121 programs of versions 1 to 7, 54 have `second_program` or `third_program` in their names: the 23 second programs of version 6,
and 29 second programs and 2 third programs added in version 7. Each checks statements that another program also checks,
by another method; their docstrings state the arithmetic each uses. Where two programs check the same statement, their
results agree. The other 67 programs are the first programs. Five helper modules also have `second_program` in their
names: the library of the second programs of Appendix A.2, the exact reference of
`appendix_a_5_second_program_the_single_test_at_125.py`, and three exact modules of linear algebra that first programs
of Appendix A.5 import, `appendix_a_5_second_program_the_binary_joint_by_exact_linear_algebra.py`,
`appendix_a_5_second_program_the_full_binary_joint_by_exact_linear_algebra.py` and
`appendix_a_5_second_program_the_triple_join_by_exact_linear_algebra.py`. The two helper modules that can also be run on
their own, `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` and
`appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py`, are counted with the helper
modules and not with the programs.

Code in common was measured in two ways. By use: every module a program imports, every kernel it compiles or runs and
every program it calls, followed to the end, with docstrings, comments and the names of data files left out. By text:
the bodies of all functions of at least three statements in Python, or three semicolons in C, compared for identity
between programs. Shorter functions, such as a trace or a determinant written in one line, are left out of the second
measure.

**Version 6.** The paper of version 6 states that twenty-three of its forty-seven programs share no code with the other
twenty-four, and then names two further programs, for Proposition O and for the exact statements of the front matter.
These two, `front_matter_the_reference_mark_is_the_one_frobenius_fixed_mark_through_every_level.py` and
`front_matter_the_lines_steps_and_units_are_exact.py`, are among the twenty-four first programs: version 6 has
forty-seven programs in all. No program of version 6 uses another program, and only one uses the helper module; each of
the 23 second programs imports nothing from the 24 first programs and calls none of them. By text, three of them have a
short function whose body is identical to one in a first program: `primes_upto` (5 lines) in
`section_2_second_program_the_staircase_the_completions_and_the_splitting_of_2.py` and in
`section_2_the_length_law_and_the_staircase.py`, and `pm` (6 lines) in
`section_9_second_program_the_places_over_2_and_the_letters.py` and in
`sections_4_5_second_program_the_step_on_andersons_motive.py`, and in
`section_9_the_lifts_of_the_crossings_in_characteristic_zero.py` and in `section_10_the_family_over_seven_and_nine.py`.
The second programs of version 6:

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
- `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py`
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

**Version 7.** The second and third programs added in version 7, with the programs each checks and the code they have in
common with them:

| Second or third program | Programs it checks | Code in common with them |
|---|---|---|
| `section_10_second_program_the_move_of_each_lattice_computed_directly_modulo_pi.py` | `section_10_the_lattice_decides_where_the_modification_over_2_sits.py`, `section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py`, `section_10_the_planted_control_with_the_frames_of_q8.py` | none |
| `section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py` | `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py`, `section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py` | none |
| `section_11_second_program_the_frobenius_at_the_ramified_prime_on_every_component_by_rank_and_resultants.py` | `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py`, `section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py` | none by use; the function `letter_exponent` (4 lines) has the same body as `letter` in the first program of the four levels |
| `section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py` | `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py`, `section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py`, `section_11_the_components_of_the_ring_and_its_torsion_units.py`, `section_11_the_frobenius_lift_at_the_ramified_prime_and_the_units_of_the_torsion_extension.py` | none by use; the function `letter_exponent` (4 lines) has the same body as `letter` in the first program of the four levels |
| `section_11_second_program_the_first_polynomial_by_split_primes_and_the_form_of_d_at_7_14_and_18.py` | `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py`, `section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py` | none by use; the function `letter_exponent` (4 lines) has the same body as `letter` in the first program of the four levels |
| `appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.py` | `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | none |
| `appendix_a_2_second_program_the_closing_levels_above_30_and_level_63.py` | `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | none |
| `appendix_a_2_second_program_the_closing_words_from_3_to_120_and_the_nine_further_levels_redecided.py` | `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | none |
| `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py` | `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | none |
| `appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate.c` | `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py`, `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py` | none |
| `appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel.c` | `appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c`, `appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py` | none |
| `appendix_a_3_second_program_the_six_tuples_without_a_zero_sum_free_signing.py` | `appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c`, `appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py` | none |
| `appendix_a_3_second_program_the_sense_of_f0_the_field_of_b_and_the_squares_121_and_125.py` | `appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c`, `appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py` | none |
| `appendix_a_3_second_program_the_case_c_lifts.py` | `appendix_a_3_the_lifts_of_the_bad_tuples.py`, `appendix_a_4_the_case_c_lifts_by_17_and_19.py` | none |
| `appendix_a_4_second_program_the_subclass_counts_at_the_small_moduli.py` | `appendix_a_4_the_lifts_that_satisfy_q.py`, `appendix_a_4_the_prime_power_cases_flags_retested.py`, `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py`, `appendix_a_4_the_lifts_that_satisfy_q_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel_threaded.c` | none |
| `appendix_a_4_second_program_the_subclass_counts_at_121_and_169.py` | `appendix_a_4_the_lifts_that_satisfy_q.py`, `appendix_a_4_the_prime_power_cases_flags_retested.py`, `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py`, `appendix_a_4_the_lifts_that_satisfy_q_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel_threaded.c` | none |
| `appendix_a_4_second_program_the_subclass_counts_by_class_filtering.py` | `appendix_a_4_the_lifts_that_satisfy_q.py`, `appendix_a_4_the_prime_power_cases_flags_retested.py`, `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py`, `appendix_a_4_the_lifts_that_satisfy_q_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel_threaded.c` | none |
| `appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py` | `appendix_a_4_the_lifts_that_satisfy_q.py`, `appendix_a_4_the_prime_power_cases_flags_retested.py`, `appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py`, `appendix_a_4_the_lifts_that_satisfy_q_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel.c`, `appendix_a_4_the_prime_power_cases_kernel_threaded.c` | none |
| `appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py` | `appendix_a_4_the_irrational_values_of_b_at_17_and_19_by_sturm_sequences.py` | none |
| `appendix_a_4_second_program_the_class_sizes_at_17_and_19_by_a_convolution.py` | `appendix_a_4_the_class_sizes_that_kappa_245_needs_at_17_and_19.py` | none |
| `appendix_a_5_second_program_the_binary_test_at_a_7_kernel.c` | `appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py` | none |
| `appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py` | `appendix_a_5_the_pair_sieve.py`, `appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py` | imported by `appendix_a_5_the_pair_sieve.py`, which compares its kernel with it on samples |
| `appendix_a_5_third_program_the_pair_test_at_11_13_and_7_13.c` | `appendix_a_5_the_pair_sieve.py`, `appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py` | none |
| `appendix_a_5_second_program_the_component_pair_sieve_by_exact_linear_algebra.py` | `appendix_a_5_the_component_pair_sieve.py` | imported by the program it checks, which compares its kernel with it on samples |
| `appendix_a_5_second_program_the_component_pairs_kernel.c` | `appendix_a_5_the_component_pair_sieve.py` | none |
| `appendix_a_5_second_program_the_single_test_at_125.py` | `appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py`, `appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py` | none by use; its exact reference module has a function `legendre` (5 lines) with the same body as one in `appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py`, which the first program uses |
| `appendix_a_5_second_program_the_full_binary_table.c` | `appendix_a_5_the_full_binary_condition_table.py`, `appendix_a_5_the_full_binary_single_test_at_a_5_and_a_6.py` | none by use; the one-line function `ipow` has the same body as in `appendix_a_5_the_full_binary_joint_kernel.c`, which the first program runs |
| `appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side.c` | `appendix_a_5_the_pair_49_81.py` | none |
| `appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py` | `appendix_a_5_the_odd_triple_5_7_9.py` | imports `appendix_a_5_three_odd_components_at_a_2.py` and runs `appendix_a_5_the_odd_triples_kernel`, as the program it checks does |
| `appendix_a_5_second_program_the_twenty_levels.py` | `appendix_a_5_every_word_at_the_54_levels.py`, `appendix_a_5_every_word_at_listed_levels.py`, `appendix_a_5_every_word_at_540_660_780_and_1260.py`, `appendix_a_5_every_word_at_143_and_182.py` | none |
| `appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | `appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | none by use; the function `comp` (4 lines) has the same body as in the first program |

Twenty-eight of these 31 programs share no code by use with the programs they check, and 22 share none by either
measure. Over all 54 second and third programs, 51 share no code by use with the programs they check and 43 share none
by either measure, a second program of version 6 being measured against the first programs named with it in the coverage
table below; measured against all 24 first programs of version 6, the second count is 42. The statements of the paper
that two programs share no code hold by both measures: the second program of Proposition A.2.1 that screens in floating
point and the first, and the third program and the other two; the second program of the case-(c) lifts and the first
(Theorem A.3.19); the two programs of Proposition A.4.5; and the kernel and driver of the twenty levels and the programs
of Proposition A.5.6(i) and (ii). Of the programs written from the statement, the second program of the binary test at a
= 7, the third program of the pair test, the second program of the pair (49, 81) and the second program of the component
pairs share no code with the programs they check by either measure; the second programs of the single test at 125, of
the full binary table and of the assignment share none by use and one short function by text, as the table shows.

Measured by use over the whole folder of version 7, 81 of its 121 programs share no code with any other program: the 47 programs of
version 6 and 34 of the 74 added in version 7. The other 40 are: in Appendix A.2, the three second programs that import
the library of exact decisions, and the second program of Proposition A.2.1, which runs the kernel that
`appendix_a_5_second_program_the_twenty_levels.py` also runs; in Appendix A.3, the second program of the case-(c) lifts,
which imports the helper module of the expanded closing six-tuples of Table A.1, as do two first programs of Table A.3;
in Appendix A.4, `appendix_a_4_the_lifts_that_satisfy_q.py` with its kernel, the two programs of the flags, one of which
imports the other, with the two prime-power kernels they run, the case-(c) program of Proposition A.4.5, which imports
`appendix_a_5_every_word_at_143_and_182.py`, and two second programs of Table A.3, one of which imports the other; in
Appendix A.5, 24 programs that import one another or the exact modules of the sieves, or run the same kernels; and in
Section 10, the planted control of Remark 10.7 with the program it imports.

The programs added in version 8 are not divided into first and second programs, apart from three that have
`second_program` in their names, those of Lemma 13.4.26, Proposition 13.4.28 and Theorem 13.4.33: each checks the
statement of the paper where a check of the first program of the same statement tested it in another form, as the
section What exit status 0 means describes, and imports nothing from that program. Where a docstring calls a program a
second engine, or says it shares no code with another program, the code in common has not been measured in the two ways
described above.

## Coverage of Section 15

Each row of the table in Section 15 of the paper, with the programs that check it. The rows of Section 2.9 were added in
version 8; the programs of the other statements added in version 8, in Sections 9, 13 and 14, are listed under
Programs and runtimes, and those of the statements added in version 9 under Programs added in version 9.

| Statement (row of Section 15) | Programs | Coverage |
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
| Proposition 6.3 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | covered |
| Proposition 6.4 | `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py`, `section_6_the_frame_classes_and_their_axes.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py` | covered |
| Proposition 6.5 | `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | covered |
| Lemma 6.6 | `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py` | covered |
| Proposition 6.8 | `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` | covered |
| Theorem 7.1 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `section_7_second_program_the_trace_formula_on_the_step_matrices.py` | covered; the second program checks the identity for each of the sixteen elements of SU(2) over the eight third turns, and the step's twelve matrices against 4e1 - e3 modulo a prime for every triple of units and every third turn at the eleven closing levels and at 13 |
| Corollary 7.2 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | covered |
| Theorem 7.3 | `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py`, `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py`, `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py` | covered |
| Proposition 7.4 | `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py` | covered |
| Theorem 7.5 | `section_7_second_program_theorem_7_5_at_every_level.py`, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`, `section_7_the_whole_number_trace_on_three_pairs_of_units.py`, `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py`; the Lean proof in `absolute-shtuka-lean.zip` | covered at every level: the exhaustion of Step 6 over the 805,080 triples of the 42 candidate levels, in Z[zeta_N] and by images modulo a prime; the second exhaustion over 375,172,559 triples at the 132 further levels; every level from 3 to 2000 and level 2520 |
| Theorem 7.6 | `section_7_second_program_theorem_7_6_the_closing_levels_at_every_level.py`, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`, `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`; the Lean proof in `absolute-shtuka-lean.zip` | covered at every level: the exhaustion of Step 7 over 69,077, 389 and 14 words at the levels dividing 2520, 840 and 120, by images modulo a prime and in Z[zeta_N]; every level from 3 to 2000 |
| Theorem 7.7 | `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | covered; (a) in F_2[x] at the 594 pairs, see below |
| Remark 7.8 | `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py` | covered |
| Theorem 7.9 | the programs of Appendices A.2 to A.5, in the tables above; `verify/test_the_levels_at_which_a_six_tuple_of_unit_momenta_closes_are_exactly_seventeen.py` of github.com/thefirsthorstmann/g-theory-verify, for the sixteen identities of Proposition A.1.4 and the closing counts at sixteen levels to 30 | covered; every level from 3 to 120 and the nine further levels by the first and the third program of Appendix A.2, and every level from 3 to 84 and the nine further levels by its second program; the long runs of Appendix A.5 with the sha256 of their recorded outputs, above |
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
| Proposition 10.6 and Remark 10.7 | `section_10_the_lattice_decides_where_the_modification_over_2_sits.py`, `section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py`, `section_10_the_planted_control_with_the_frames_of_q8.py`, `section_10_second_program_the_move_of_each_lattice_computed_directly_modulo_pi.py` | covered; with a planted control: check 4 of the octahedral program holds with the sixteen elements (+-1 +-i +-j +-k)/2 and fails with the frames of Q8 |
| Section 11 | `section_11_the_chords_at_every_place.py` (Proposition 11.5), `section_11_the_ring_of_nine_and_the_levels_with_six_units.py`, `section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`, `sections_9_to_11_second_program_the_chart_the_partial_frobenii_and_the_transposition.py`, `section_9_second_program_the_places_over_2_and_the_letters.py`, `sections_6_to_11_the_statements_in_exact_arithmetic.py` | covered |
| Proposition 11.6 | `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py` (with `--true-lift`), `section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py`, `section_11_the_frobenius_at_3_solved_on_the_full_ring_at_level_9.py`, `section_11_the_frobenius_lift_at_the_ramified_prime_and_the_units_of_the_torsion_extension.py`, `section_11_second_program_the_frobenius_at_the_ramified_prime_on_every_component_by_rank_and_resultants.py`, `section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py`, `section_11_second_program_the_first_polynomial_by_split_primes_and_the_form_of_d_at_7_14_and_18.py`, `section_11_the_components_of_the_ring_and_its_torsion_units.py`, `section_11_the_valuations_of_beta_at_3.py` | covered, at level 9 also by resultants, in two programs; four of these programs also check the text of Section 11 around the proposition: the Frobenius lift at the ramified prime, the components of S (x) Q and the units of the torsion extension, and the valuations at 3 of a root beta of 8x^6 - x^3 + 8 |
| Front matter | `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` (the identity of a repeated step), `front_matter_the_reference_mark_is_the_one_frobenius_fixed_mark_through_every_level.py` (Proposition O, to level 600), `front_matter_the_lines_steps_and_units_are_exact.py` (the product of the chords from one mark; the chords and their two lengths; steps 2 to 5), `front_matter_the_marks_carry_the_product_formula_at_every_place.py` (the product formula at every place) | covered; step 3 and the ratio of the two lengths in part in floating point |

## Working labels in the recorded outputs

The recorded outputs in `data/` are byte-for-byte copies, because programs read them, so they keep the labels under
which their runs were made. Some programs match these labels, and one prints a line of them. The labels correspond to
the programs and statements as follows.

| Label | Where it occurs | Program or statement |
|---|---|---|
| `output_S4`, `S4` | `data/`: the outputs of the triple join, the odd triples, three odd components at a = 2 and the assignment; `S4` is also a variable of `appendix_a_5_the_odd_triple_5_7_9.py` and `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py`, and `output_S4` is in the pattern of the `plumbing` line below | the recorded output of `appendix_a_5_the_component_pair_sieve.py` (`data/appendix_a_5_the_component_pair_sieve.out.txt`): the 34 pairs of components of Proposition A.5.5(ii) |
| `output_S6` | `data/appendix_a_5_the_full_binary_condition_table.out.txt`, control (3) | the recorded output of `appendix_a_5_the_coarse_binary_condition_table.py` (`data/the_coarse_binary_condition_table.out.txt`): the coarse binary table of class 3 of Table A.4 |
| `output_S8b`, `R7 Extension 3` | `data/appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.out.txt` | the recorded output of `appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.py`: the cells (5, 9) and (7, 9) at a <= 1, which with the ten cells of the triple join make the twelve cells of Proposition A.5.5(v) |
| `R1/R2`, `R4`, `R5`, `R6`, `R7`, `R8`, `R9`, `R3`, `R12`, each followed by a short description | the class counts of the same recorded output, which `appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` prints as "the combination's printed counts" | the classes 1 to 9 of Table A.4, in this order: class 1, Proposition A.5.5(i); class 2, (ii); class 3, Lemma A.5.4, (iii) and the coarse binary table; class 4, (iv); class 5, (v); class 6, (vi); class 7, (vii); class 8, Proposition A.5.6(i); class 9, Proposition A.5.6(ii). These labels are not the rejections (R1), (R2) and (R2') of Definition A.5.3 |
| `R1`, `R2`, `R2p`, `R3`, `R4` in the lines of the sieves, kernels and tables | `outputs/` and `data/` | the rejections of the occupancy test: (R1), (R2) and (R2') of Definition A.5.3, and R3 and R4, the value B required to vanish at a component (setting L only), as each program's header states |
| "the combination" | the output of `appendix_a_5_second_program_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | `appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` |
| the label that opens the last line, before "controls hold as sets True" | `data/appendix_a_5_every_word_at_540_660_780_and_1260.out.txt` | the verdict line of `appendix_a_5_every_word_at_540_660_780_and_1260.py`: the controls and the four levels 540, 660, 780 and 1260 with m2 < N/2, Proposition A.5.6(ii) |
| the name of the kernel in check A3 | `data/appendix_a_5_the_odd_triple_5_7_9.out.txt` | `appendix_a_5_the_component_pair_sieve_kernel.c`; the program in this folder prints this name in its place |
| `stage 1` | `data/appendix_a_5_the_odd_triple_5_7_9.out.txt`, check A2 | the recorded output of `appendix_a_5_three_odd_components_at_a_2.py`: the triples (3, 7, 11) and (5, 7, 11) of Proposition A.5.5(vii); the program in this folder prints this name in its place |
| `STAGE 3` | `data/appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.out.txt`, its last line; matched by `appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | the verdict line of `appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py`: the control and the triples (3, 5, 11) and (3, 5, 13) of Proposition A.5.5(vii); the program in this folder prints "Proposition A.5.5(vii), (3,5,11) and (3,5,13): control ..." |
| `plumbing` | `data/appendix_a_5_three_odd_components_at_a_2.out.txt`; matched by `appendix_a_5_the_assignment_of_the_divisors_to_the_classes_of_table_a_4.py` | the input check of `appendix_a_5_three_odd_components_at_a_2.py`: the 150 survivors at (7, 11) in setting U, read from the recorded output of the component pair sieve, pass the pair test again; the program in this folder prints "input check" |

Some docstrings and printed lines of the programs added in version 8 use, for the steps of a proof, the labels of the
notes from which the programs were written, and some names in their code keep the names under which they were written.
The four notes that the battery of Section 14.4 reads, in `data/section_14_4_the_notes_that_the_twelfth_test_reads/`,
are copies and keep their own labels. The labels correspond to the statements of the paper as follows.

| Label | Where it occurs | Program or statement |
|---|---|---|
| `Lemma H` | the programs of Propositions 9.18′ and 9.18″ and the two programs of Proposition 9.29, in docstrings and printed lines | Proposition 9.29, its first part: the letters carry canonical lifts |
| `Lemma 2`, `Lemma 3` | six programs of subsection 13.4 | Lemma 13.4.4: Lemma 2 is its first sentence, on the sign changes of the entries, and Lemma 3 its last sentence, the parity condition |
| `Theorem 21`, `Lemma 21.1` to `Lemma 21.14`, `Table 84.2` | the programs of necessity at 84, `section_13_4_lemma_13_4_14_the_five_value_rows_and_the_collapse_of_the_triples.py`, `section_13_4_lemma_13_4_15_the_pure_pairs_and_the_last_orbit_of_the_range_test.py` and `section_13_4_the_rules_derived_from_the_orbit_representatives.py` | the paragraph "Necessity at 84 is read from one class function on ℤ/7" of subsection 13.4 (n = 21); Lemma 21.14 is Lemma 13.4.14, and Table 84.2 is the table of the fourteen rows at 84 that the lemmas leave |
| `Theorem 9`, `Lemma 9.1`, `Lemma 9.2`, `Lemma 9.4`, `Lemma 36.1` | the two programs of necessity at 36 and `section_13_4_the_rules_derived_from_the_orbit_representatives.py` | the paragraph "Necessity at 36 is an equation in sixth roots of unity" of subsection 13.4 (n = 9); these labels are not statements of Section 9 |
| `Proposition 15`, `Lemma 15.R`, `Lemma 60.1` to `Lemma 60.13` | eight programs of subsection 13.4 on the level 60 and the helper module of the residual check | the paragraph "Necessity at 60 is read from one class function on ℤ/5" of subsection 13.4 (n = 15) |
| `Proposition 5`, `Lemma 5.R`, `Lemma 20.1`, `Lemma 20.2` | the programs of necessity at 20, the helper module of the residual check and `section_13_4_the_rules_derived_from_the_orbit_representatives.py` | the paragraph "Necessity at 20 is read at the prime above 5" of subsection 13.4 (n = 5) |
| `Lemma N.1` to `Lemma N.5`, `Lemma N.12`, `Theorem N.7` to `Theorem N.10`, `Proposition N.13` to `Proposition N.15` | the programs of necessity at 28, 44, 52 and 68, of Rules 13.4.10 to 13.4.13 and of necessity at 84 and 60, and `section_13_4_theorem_13_4_27_the_class_conditions_modulo_16.py`, the two programs of Proposition 13.4.28 and `section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py`, in docstrings and printed lines | the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at a prime" of subsection 13.4: N.1 gives the weights on the hexagon, N.2 is the parity lemma, N.3 the complement rule, N.4 that a closing word is a pattern of the class sums, N.5 the symmetries and the reduction to orbits, N.7 to N.10 the levels 68, 44, 28 and 52, N.12 the class conditions modulo 4, and N.13 to N.15 the written proofs at 52, 44 and 28 |
| `Theorem A`, `Lemma B`, `Lemma B'` | `section_13_4_lemma_13_4_30_and_proposition_13_4_32_the_parity_condition_and_the_order_of_two.py`, in its docstring and printed lines, and `section_13_4_theorem_13_4_33_second_program_the_weight_criterion.py`, in its docstring | Theorem A is Lemma 13.4.30, the parity condition in characteristic two; Lemma B and Lemma B' are Lemma 13.4.31(i) and (ii), on the sums of six powers of 2 |
| `Theorem B.3`, `Theorem B.4` | `section_13_4_proposition_13_4_2_the_levels_3_4_6_8_and_12.py` | Proposition 13.4.2 at the levels 4 and 8 |
| `Proposition C.5` | `section_13_4_library_necessity_at_60_and_20_the_residual_check.py` | the closing of the words that are symmetric under the Galois group, part of the sufficiency in Theorem 13.4.1 |
| `op4`, `OP4`, `op4_normalize`, `from_op4`, `to_op4`, `op4b_core` | names in the code of eight programs of subsection 13.4 | `op4` a closing set read from `data/section_13_4_the_closing_two_axis_words_at_the_odd_levels/` and `OP4` that folder; `op4_normalize` the normalization of Lemma 13.4.5(ii), and `from_op4` and `to_op4` the change from it to the pair (c, S) of the rules and back; `op4b_core` the name under which two programs import `section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py` |
| `op2_a_prefix` | five programs of subsection 13.2 | the module name under which they run the part of `section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py` before its loop V5 |
| `f8`, in `test_fewest_crossings_across_circles_an_independent_check_for_f8` | the name of a test of `section_14_4_library_the_closure_and_the_requirements_of_the_logical_definition.py`, which it prints when run on its own | the search of Lemma 2.23, which the test checks independently |
| `foundations_battery` | four programs of Section 2.9 on V and `section_14_4_the_turns_alone_and_the_lines_that_all_six_maps_keep.py` | the module name under which they import the battery of Section 14.4, `section_14_4_theorem_14_3_without_a_count_the_records_of_the_returns_and_the_single_field.py` |
| `Theorem 1`; Results 1, 2, 7 and 8 and Results 47 to 60; `Result P5.5`; the file names of notes | the battery of Section 14.4, `section_14_4_library_the_crossings_of_the_line_stated_as_a_description.py`, `section_14_4_library_the_premise_ledger_and_its_count.py`, and the four notes in `data/section_14_4_the_notes_that_the_twelfth_test_reads/` | the statements of the four notes, which the twelfth test of the battery finds in place and the two helper modules read, under the labels of the notes |

## Working labels of the files added in version 9

The docstrings of the programs added in version 9 name the statements they check by the paper's numbering. A few labels
remain in docstrings, printed lines and code. They correspond to the statements of the paper as follows.

| Label | Where it occurs | Program or statement |
|---|---|---|
| `Definition 6.1`, `Definition 6.2` | the docstrings and outputs of the programs of Theorem 13.5.1, and the docstring of the program of the data of Definition D | Definitions 6.1 and 6.2 of the paper (Section 6), as printed |
| `Proposition F1`, `F2`, `F3(a)`, `F3 (b)`; `B2`, `B3` | the docstrings of three programs of Section 14.8; `B2` and `B3` are printed by `section_14_8_the_genus_and_the_torus_drawings_of_the_figure_and_of_the_seventy_drawings_with_the_triangle.py` | F1, F2 and F3 of Section 14.8, as printed; `B2` is Proposition F2 and `B3` is Proposition F3(a) |
| `R1`, `R2`, `R3`, `R4` | the docstring and printed lines of `section_13_11_the_two_orientations_and_their_mixtures_at_the_four_pairs.py` | R1 and R2 are Corollary 13.11.17j, R3 is Proposition 13.11.17l, R4 is Proposition 13.11.17n |
| `C4`, `C1''` | printed lines of `section_13_11_the_hermitian_form_where_the_leg_moves_the_level_points_the_four_equations_and_two_examples.py` | the two examples of Proposition 13.11.15(iii) and (iv): `C4` the one with w = c(alpha)/alpha, `C1''` the one with u = zeta_N^e |
| `B-3`, `B-4` | the docstring and printed lines of the program of the two-sided formal solutions in Section 13.12 | two other matrices, for comparison, which the docstring defines |
| `r4_o_definitions` | one line of the code of `section_13_1_the_family_for_the_letter_5_at_level_7_through_the_inverse_twist.py` | the module name under which it runs the definitions of the program of the leg space over the integers |
| `e4_enumerate`, `EXCHANGE-SUBSETS-TRIED` | the usage line and a printed line of `section_2_9_proposition_2_31_every_admissible_line_on_eighteen_marks_and_its_least_exchange.c` | the name of the compiled enumeration of Proposition 2.31, and the numbers of pairs, triples and quadruples of exchanges that it tried |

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
- Proposition 6.4: the axes of the 24 rotations of the cube are classified in floating point at 1e-9 in `section_6_the_frame_classes_and_their_axes.py`; `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_cases_that_fail_one_clause.py` checks the statement with the frames as signed permutation matrices in integer arithmetic.
- Theorem 7.5 and Section 8: floating-point screens over all embeddings, at 1e-7 to level 300 (`section_9_second_program_the_chart_and_the_sweep_of_the_trace.py`) and at 1e-9 for every N and b to 200 (`section_8_the_division_writes_the_walk.py`). Exact: `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` at every level to 2000 and at 2520, and `section_7_the_whole_number_trace_on_three_pairs_of_units.py`. The six-letter divisions with complement halves are among the words `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` decides, since their momenta a, ab, ab^2 lie on three distinct pairs.
- Theorem 7.6: kappa = 175 at level 28 and 3 at level 36, at 1e-9 with invariance under every unit (`sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`). Exact: `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py`.
- Theorem 7.7(a): the values Phi_n(-1), formed as products of complex numbers and checked to be odd whole numbers at 1e-6 (`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`). Exact: `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`.
- Remark 7.8: 8 tr V for the five frame classes at levels 7, 9, 14 and 18 and both generators, whole within 1e-9 (`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`). Exact: `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`.
- Theorem 7.9, Propositions A.2.1 and A.2.2: `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py` screens T = 8 tr W from the matrix product in double precision, passing a six-tuple when kappa lies within 10^-8 of a whole number, and decides each passed six-tuple exactly in a prime field by Proposition A.1.3(iii); the screen rests on a bound of 10^-11 for the rounding error of kappa, argued and not certified, with which the largest rounding error measured on the closing six-tuples is compared. Its kernel is also run by `appendix_a_5_second_program_the_twenty_levels.py`, which measured a largest rounding error of 2.8e-13 at the levels from 3 to 84. `appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate.c` screens at 10^-9 and decides each passed six-tuple by its conjugates, computed in floating point, with an error bound that its comment argues and does not certify; it reports the largest rounding it meets. Exact: `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` and the three second programs of Proposition A.2.1 that import the library of exact decisions.
- Table A.1: the 64-term form of Lemma A.1.1 in `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` is compared with the matrix product in floating point on seeded six-tuples, as a check of its transcription. Exact, in the same program: the closing six-tuples are then tested in exact arithmetic.
- Lemma A.4.4: values for the factors of R_(n,kappa) with every root in [-16, 16] are compared at 60 digits with mpmath (`appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py`). Exact: `appendix_a_4_the_irrational_values_of_b_at_17_and_19_by_sturm_sequences.py`, by Sturm sequences.
- Proposition 8.3: the two values at level 13, (-7 +- 5 sqrt 13)/2, with sum -7 and product -69, at 1e-9 (`section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`) and to six decimals (`sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`). Exact: `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`; the levels themselves are found in exact arithmetic (`sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_8_the_division_writes_the_walk.py`).
- Step 3 of the front matter: no rate p/q in lowest terms with q from 2 to 36 returns at a full turn, every such phase lying more than 0.17 from 1; the cube root of unity of the rate 1/3 lies more than 1 from 1; the nine ninth roots of unity lie more than 0.68 apart (`front_matter_the_lines_steps_and_units_are_exact.py`). Exact, in the same program: the whole rates from -4 to 4 return, the rate 1/2 gives -1, and the ninth power of each ninth root is 1.
- The product formula in the front matter: the eight chords from one mark on nine marks multiply to 9 within 1e-12 (`front_matter_the_lines_steps_and_units_are_exact.py`). Exact, in the same program: the product of 1 - zeta^k over k = 1, ..., N - 1 is N in Z[zeta_N] for every N from 2 to 60.
- The product formula at every place: the p - 1 chords to the polygon of p marks multiply to p within 1e-40 for every prime below 60 (`front_matter_the_marks_carry_the_product_formula_at_every_place.py`). Exact, in the same program: the product reduced modulo Phi_N is p for every prime p below 60 and every level N up to 200 of Proposition 2.5 that p divides.
- The two lengths of the measured figure's lines: their ratio equals 1 + 2cos(4 pi/9) within 1e-14 (`front_matter_the_lines_steps_and_units_are_exact.py`). Exact, in the same program: the ratio has degree 3, and the two lengths against the radius have degrees 2 and 6.

In the programs added in version 8, the following checks are made in floating point:

- Subsection 13.4: the closed form of the 64 weights is compared with the 2 x 2 matrix product at 1e-9 on 400 seeded
  random words, and the closing sets at n = 5, 9, 15 and 21 are found by a floating screen at 1e-6 followed by the exact
  decision of every word the screen keeps (`section_13_4_lemma_13_4_4_the_weights_and_the_closing_sets.py`; exact, in
  the same program: the closed form against the symbolic expansion). The splitting of the trace into two class sums,
  which the text proves, is also checked numerically at 1e-9: at the level 84 on 2,000 seeded random words of each tail
  (`section_13_4_necessity_at_84_the_placements_of_the_residues_mod_7.py`), and at the level 60 on every parity-allowed
  word (`section_13_4_necessity_at_60_the_one_class_function_and_the_two_types.py`); both programs import the floating
  evaluation of `section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py`.
  `section_13_4_library_the_axis_walk_at_level_4n.py` holds entries of Z[zeta_8]/2 as complex floating values, each
  rounded and checked at 1e-9.
- Proposition 13.1.7: exact elements of Q(zeta_28) are also evaluated at its complex embeddings, as a second reading of
  an exact statement (`section_13_1_proposition_13_1_7_the_leg_on_the_toric_line_and_where_it_can_go.py`).
- Subsection 13.1: the search for elements of Z[zeta_28] of norms 8, 49, 169, 29, 113 and 197 evaluates norms at the
  complex embeddings and rounds them; each element it finds is confirmed by its exact norm, a resultant with Phi_28
  (`section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py`).
- Proposition 13.4.29: the weights of the 32 terms with l odd, powers of i, are checked to be +-1 and to have a sum of
  modulus 16 in complex floating point at 1e-12 (`section_13_4_proposition_13_4_29_the_cosine_part_at_a_prime_power.py`;
  exact, in the same program: the cosine part in coordinates in Z[zeta_4N]).

## AI assistance

These programs were developed with AI assistance (Anthropic's Claude). Every assertion is machine-checked, and the
author holds sole responsibility for all claims.

## License

MIT; see `LICENSE`.
