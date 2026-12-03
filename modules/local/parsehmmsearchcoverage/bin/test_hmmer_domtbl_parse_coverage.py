"""python3 test_hmmer_domtbl_parse_coverage.py — coordinates checked against seqkit 2.8.2 output."""
from hmmer_domtbl_parse_coverage import ali_nt_span, deoverlap

# >r1_frame=2_begin=8_end=16 "TRV": T is read 8..10, V is 14..16
assert ali_nt_span(2, 8, 16, 1, 1) == (8, 10)
assert ali_nt_span(2, 8, 16, 1, 3) == (8, 16)
# >r1_frame=-1_begin=18_end=60 (seqkit's begin is one low): residue 1 is read 58..60, 14 aa end at 19
assert ali_nt_span(-1, 18, 60, 1, 1) == (58, 60)
assert ali_nt_span(-1, 18, 60, 1, 14) == (19, 60)
# >r1_frame=-2_begin=3_end=26 "TRVKPGFT"
assert ali_nt_span(-2, 3, 26, 1, 8) == (3, 26)


def hit(ev, lo, hi, acc='PF1', score=10.0):
    return (ev, ev, score, acc, 50, 1, 10, lo, hi, 't')


# abutting spans both kept, a 1-nt overlap loses to the better E-value, ties go to the higher score
assert [h[3] for h in deoverlap([hit(1e-5, 11, 20, 'B'), hit(1e-9, 1, 10, 'A')])] == ['A', 'B']
assert [h[3] for h in deoverlap([hit(1e-5, 10, 20, 'B'), hit(1e-9, 1, 10, 'A')])] == ['A']
assert [h[3] for h in deoverlap([hit(1e-9, 1, 10, 'A', 5.0), hit(1e-9, 5, 12, 'B', 9.0)])] == ['B']
print('ok')
