# Programs for "The Absolute Shtuka on Discrete Terms"

Christian Horstmann, *The Absolute Shtuka on Discrete Terms: A candidate object through the division of one by seven,
with two legs at level seven and one at level nine* (2026), version 7. doi:10.5281/zenodo.25584453. ORCID 0009-0006-8623-9937.

These programs check the finite statements of the paper, in the order of its Section 14 (Verification), and make the
computations of its Appendix A, which proves Theorem 7.9. Each program opens with a docstring, or for a C file a comment,
that names the statements it checks, by the paper's numbering, and states what it computes and in which arithmetic. Where
a program prints a label from an earlier numbering of the statements, or writes the step V of the paper as U, its
docstring gives the correspondence. The programs written for version 1 cite its identifier, doi:10.5281/zenodo.25237676, and two of them, `section_7_the_exact_sweep_of_the_whole_number_trace_and_the_closures.py` and `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, name Theorem 7.6 by its label in version 1, Remark 7.6. The two programs added in version 3, whose names begin with `front_matter_`, check the front matter, the three sections added in version 3, one before the Overview and two after it; they cite the identifier of all versions, doi:10.5281/zenodo.25237675. The two programs added in version 5, `section_11_the_chords_at_every_place.py` for Proposition 11.5 and `front_matter_an_identity_comes_only_from_a_return_to_the_first_step.py` for the statement on the identity of a repeated step in the logical definition, cite the same identifier. The six programs added in version 6, `section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py` and `section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py` for Lemmas 2.19 and 2.20 and Theorems 2.21 and 2.22, `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` for Proposition 6.8 and `front_matter_the_marks_carry_the_product_formula_at_every_place.py` for the statement on the product formula in the logical definition, and `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py` and `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py` for the proof of Theorem 7.3, cite it too. The 94 files added in version 7 cite doi:10.5281/zenodo.25584453:
thirteen programs of Sections 10 and 11, for Proposition 10.6, Remark 10.7 and Proposition 11.6, and the programs,
helper modules and kernels of Appendix A, Sections A.2 to A.5.

The folder holds 142 programs and modules: 121 programs that are run on their own, 110 in Python and 11 in C; 8 helper
modules, which programs import, two of which can also be run on their own, to write the closing six-tuples of Table A.1
or to validate a method of Table A.3; and 13 C kernels, which programs run. It also holds the folder `data/`, with the
files that the programs of Appendix A read, and the folder `outputs/`, with the outputs of the runs of version 7 reported
below.

## Requirements

- Python 3. The runs reported below used Python 3.9.6.
- sympy (1.14.0) and numpy (2.0.2); scipy (1.13.1) for
  `section_2_second_program_the_figures_at_nine_and_729_marks.py`; mpmath (1.3.0, installed with sympy) for
  `section_2_second_program_the_switches_the_premises_and_the_middle.py`,
  `front_matter_the_marks_carry_the_product_formula_at_every_place.py` and
  `appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py`.
- A C compiler with POSIX threads, for the 24 C files of Appendix A. The runs reported below used Apple clang 17.0.0 on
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

The 347 files of `data/` are listed with their sha256 in `data/SHA256SUMS.txt`; from `data/`, the command
`shasum -a 256 -c SHA256SUMS.txt` (or `sha256sum -c SHA256SUMS.txt`) checks them. Some contents occur under two or
three names, because programs read them under each name: 110 contents, whose further copies take 3,260,489 bytes. The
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
- `data/orbits_for_the_component_pairs_kernel/reps_O_5_3_U.txt` and `data/remaining_after_every_exclusion_U.txt`, both
  empty.

Work files go to `work/` in this folder; each program that writes there creates it when it is missing. Among them,
`appendix_a_3_second_program_the_case_c_lifts.py` writes its files of candidates there and removes them when no pair is
accepted, and `appendix_a_4_the_prime_power_cases_flags_retested.py` and
`appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py` write there the lifts that pass
(`prime_power_passing_*.txt`), which they read back. A program that reads a file written there by another program says so
in its docstring ("Run it after ..."), and the commands below are in an order that respects this. No program writes into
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

## How to run

One program:

```
python3 section_2_the_length_law_and_the_staircase.py
```

Sections 2 to 11 and the front matter, every program from this folder, each output kept beside its program and the exit
status printed:

```
for f in section_*.py sections_*.py front_matter_*.py; do python3 "$f" > "${f%.py}.out" 2>&1; echo "$? $f"; done
python3 section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py --true-lift
```

The second line runs the program of Proposition 11.6 at the four levels with the map of the paper; see the next section.
Every output is the same from run to run apart from the times printed. With sympy 1.13 or later,
`sections_6_to_11_the_statements_in_exact_arithmetic.py` and five programs of Sections 10 and 11,
`section_10_second_program_the_move_of_each_lattice_computed_directly_modulo_pi.py`,
`section_11_second_program_the_frobenius_at_3_by_resultants_controls_and_every_extension.py`,
`section_11_the_frobenius_lift_at_the_ramified_prime_and_the_units_of_the_torsion_extension.py`,
`section_11_second_program_every_extension_the_scalars_and_powers_of_the_step_and_the_root.py` and
`section_11_second_program_the_first_polynomial_by_split_primes_and_the_form_of_d_at_7_14_and_18.py`, print a
SymPyDeprecationWarning (ordered comparisons with modular integers) on stderr; it is raised inside sympy's factorization
and polynomial routines and does not affect the results.

The ten programs of version 6 that define tests also run under pytest, with the same checks (89 tests, 2.1 min):

```
python3 -m pytest front_matter_*.py section_2_the_crossings_of_a_step_in_dedekind_sums_and_the_fewest_at_every_prime.py section_2_second_program_the_crossings_and_the_dedekind_sums_in_whole_numbers.py section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py section_11_the_chords_at_every_place.py section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py
```

`appendix_a_5_second_program_the_pair_sieve_by_exact_linear_algebra.py` has a function named `test_exact` that takes
arguments; the program is run with python3, not under pytest, which reports that function as an error.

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
control (1) above. In a run of this folder as deposited, after its C files were compiled, every program and
configuration whose runtime in the tables below is under one minute was run again, with the programs whose work files
they read: 89 commands, three at a time, in 6.2 min. Each exited with status 0. Where `outputs/` holds the output of the
same command, the two agree as sets of lines, apart from times and the place of the sympy installation in the warning
above.

## Programs and runtimes

Runtimes were measured on one machine (Intel Xeon W-2140B, 3.2 GHz, 16 logical processors). The programs of version 6
were timed one at a time, all on 21 December 2026 for version 6, with every program exiting with status 0; the 47 take
14.3 min one after another. The programs added in version 7 were timed with the number of threads or processes stated,
while other computations were running on the machine, so that some took 1.2 to 2 times the runtimes their docstrings
give. For a program whose full run is long, the table gives the recorded runtime of the full run, marked recorded, and
the runtime of the configuration run here; the section Long runs gives the sha256 of the recorded outputs. Files whose
names contain `second_program` or `third_program` belong to the independent programs described in the section after
it. Kernels and helper modules have a row each, which names the programs that run or import them.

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

### Appendix A.2

| Program | Statements checked | Runtime |
|---|---|---|
| `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` | Propositions A.2.1 and A.2.2 and Table A.1 | one level per run; 86 s for the levels 3 to 70 in 4 processes; in one process, about 80 min for 71 to 120 and 88 min for the nine further levels |
| `appendix_a_2_second_program_every_word_to_30_the_first_momentum_and_the_conjugates.py` | Proposition A.2.1 and Table A.1 at the levels from 3 to 30 | 4.0 min |
| `appendix_a_2_second_program_the_closing_levels_above_30_and_level_63.py` | Proposition A.2.1 and Table A.1 at the levels 36, 44, 52, 60, 63, 68 and 84 | 14 min |
| `appendix_a_2_second_program_the_closing_words_from_3_to_120_and_the_nine_further_levels_redecided.py` | Proposition A.2.1 and Table A.1 | 2 s |
| `appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates.py` | helper module: the exact decision of Proposition A.1.3(i) by Galois coordinates | imported by the three programs above it |
| `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py` | Propositions A.2.1 and A.2.2 and Table A.1 | 2.1 min (7 threads) |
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
| `appendix_a_4_the_lifts_that_satisfy_q_kernel.c` | Table A.3 (the column Q), used in the proof of Proposition A.4.3 | 78 s from 9 to 289 (4 threads) |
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

## Independent second and third programs

Of the 121 programs, 54 have `second_program` or `third_program` in their names: the 23 second programs of version 6,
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

Measured by use over the whole folder, 81 of the 121 programs share no code with any other program: the 47 programs of
version 6 and 34 of the 74 added in version 7. The other 40 are: in Appendix A.2, the three second programs that import
the library of exact decisions, and the second program of Proposition A.2.1, which runs the kernel that
`appendix_a_5_second_program_the_twenty_levels.py` also runs; in Appendix A.3, the second program of the case-(c) lifts,
which imports the helper module of the expanded closing six-tuples of Table A.1, as do two first programs of Table A.3;
in Appendix A.4, `appendix_a_4_the_lifts_that_satisfy_q.py` with its kernel, the two programs of the flags, one of which
imports the other, with the two prime-power kernels they run, the case-(c) program of Proposition A.4.5, which imports
`appendix_a_5_every_word_at_143_and_182.py`, and two second programs of Table A.3, one of which imports the other; in
Appendix A.5, 24 programs that import one another or the exact modules of the sieves, or run the same kernels; and in
Section 10, the planted control of Remark 10.7 with the program it imports.

## Coverage of Section 14

Each row of the table in Section 14 of the paper, with the programs that check it.

| Statement (row of Section 14) | Programs | Coverage |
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
| Lemma 6.6 | `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py`, `section_11_the_frobenius_at_the_ramified_prime_at_the_four_levels.py` | covered |
| Proposition 6.8 | `section_6_the_twist_has_no_leg_above_an_odd_prime_at_any_level.py` | covered |
| Theorem 7.1 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `sections_7_8_the_frame_table_the_units_over_2_and_level_13_in_exact_arithmetic.py`, `section_7_second_program_the_trace_formula_on_the_step_matrices.py` | covered; the second program checks the identity for each of the sixteen elements of SU(2) over the eight third turns, and the step's twelve matrices against 4e1 - e3 modulo a prime for every triple of units and every third turn at the eleven closing levels and at 13 |
| Corollary 7.2 | `sections_6_to_11_the_statements_in_exact_arithmetic.py`, `section_11_the_ring_of_nine_and_the_levels_with_six_units.py` | covered |
| Theorem 7.3 | `section_7_the_converse_of_theorem_7_3_by_two_counts_of_signed_sums.py`, `section_7_second_program_theorem_7_3_for_the_sixteen_matrices_by_images_modulo_a_prime.py`, `sections_6_7_the_closing_tuples_and_the_sign_of_the_step.py`, `sections_6_to_8_second_program_the_number_side_in_exact_arithmetic.py` | covered |
| Proposition 7.4 | `section_7_the_frame_classes_the_levels_to_400_and_the_weight.py`, `sections_6_7_second_program_the_admitted_levels_the_frames_and_the_rivals.py` | covered |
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
- Theorem 7.9, Propositions A.2.1 and A.2.2: `appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py` screens T = 8 tr W from the matrix product in double precision, passing a six-tuple when kappa lies within 10^-8 of a whole number, and decides each passed six-tuple exactly in a prime field by Proposition A.1.3(iii); the screen rests on a bound of 10^-11 for the rounding error of kappa, argued and not certified, with which the largest rounding error measured on the closing six-tuples is compared. Its kernel is also run by `appendix_a_5_second_program_the_twenty_levels.py`, which measured a largest rounding error of 2.8e-13 at the levels from 3 to 84. `appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate.c` screens at 10^-9 and decides each passed six-tuple by its conjugates, computed in floating point, with an error bound that its comment argues and does not certify; it reports the largest rounding it meets. Exact: `appendix_a_2_the_closing_six_tuples_at_one_level_by_one_embedding_modulo_a_prime_and_exact_confirmation.py` and the three second programs of Proposition A.2.1 that import the library of exact decisions.
- Table A.1: the 64-term form of Lemma A.1.1 in `appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py` is compared with the matrix product in floating point on seeded six-tuples, as a check of its transcription. Exact, in the same program: the closing six-tuples are then tested in exact arithmetic.
- Lemma A.4.4: values for the factors of R_(n,kappa) with every root in [-16, 16] are compared at 60 digits with mpmath (`appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py`). Exact: `appendix_a_4_the_irrational_values_of_b_at_17_and_19_by_sturm_sequences.py`, by Sturm sequences.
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
