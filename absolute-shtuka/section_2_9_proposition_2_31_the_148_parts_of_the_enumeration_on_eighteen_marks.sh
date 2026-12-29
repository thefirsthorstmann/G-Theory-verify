#!/bin/bash
# The 148 registered parts on eighteen marks: part r is the r-th pair (second mark, third mark) in the order of the
# search (e4_enumerate 6 148 r). Every line has exactly one such pair, so the parts cover the enumeration once.
# Six parts run at a time; each part writes parts18/part_<r>.out.txt and ends with its exit status.
cd "$(dirname "$0")"
seq 0 147 | xargs -P 6 -I{} sh -c './section_2_9_proposition_2_31_every_admissible_line_on_eighteen_marks_and_its_least_exchange 6 148 {} > data/section_2_9_the_148_parts_on_eighteen_marks/part_{}.out.txt 2>&1; echo "exit $?" >> data/section_2_9_the_148_parts_on_eighteen_marks/part_{}.out.txt'
