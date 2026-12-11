"""Detection thresholds shared by the scripts that re-derive a gene's verdict.

detection.py derives the ambient band from the data: AMB_LO and AMB_HI are the
smallest and largest nucleus-weighted detection rates among the three ambient
markers P2RY12, PLP1 and RBFOX3. On the deposited inputs that band is
0.13421-0.17614, and the manuscript reports it rounded to 0.134-0.176.

The rounded bounds are what conditions.py, final.py and fig3.py use, and they
are the published values. They lived as separate literals in those three files
until they were collected here; the numbers are unchanged by that move.

Do not replace them with the computed band without regenerating and
re-depositing. The two are not interchangeable: the upper bound is set by
RBFOX3 itself, whose detection rate is 0.17614, so RBFOX3 is at/below ambient
against the computed edge and observable against the rounded one. The
difference is inert today because all three consumers filter to in_panel genes
before scoring a verdict and RBFOX3 is not in the panel; of the 44 panel genes
the nearest to the rounded edge is CASP3 at 0.19281, some 120 times the width
of the gap. It is recorded because a changed panel would make it live.
"""

FLOOR = 0.02
AMB_LO = 0.134
AMB_HI = 0.176

AMBIENT = ["P2RY12", "PLP1", "RBFOX3"]
