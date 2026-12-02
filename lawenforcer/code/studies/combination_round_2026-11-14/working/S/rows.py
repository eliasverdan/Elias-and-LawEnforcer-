# Row data for S_TABLE.csv (Agent S, 14 Nov 2026). One dict per structure or mechanism that SUPPLIES something.
# Labels inside cells: [R] file:line (N = ROOT/spectral_route_2026-09/notes/; aliases as in
# N/state_structures_2026-11-14/working/K_LEDGER.txt: BIG, SPEC, RC = requirements_audit REPORT_C, RA-D = its
# DISPOSITIONS, GLN = N/gl_mechanisms_2026-11-06/NOTE.md, CK2 = cone_k2 SYNTHESIS, KL = K_LEDGER, QSA = Q_SCREEN_A,
# BNL = box_null_loops NOTE, HP = higgs_parity_scoping NOTE); [I] Agent S inference.
# Definitions (coordinator's correction of 14 Nov, = RC l.375-377): N1 = Li's sign (rank one against the spread,
# kappa); N2 = the orientation eta_eff (D5 against E inside the rank-one orbit). The decuplet-below-sextet mass
# ordering is tagged separately as "ordering(10,1,3)<sextet".
# Cells use ';' to separate items inside a column. supply_tags / cost_tags are the normalised tags for chain matching
# (vocabulary in S_REPORT.txt sec. 2).

ROWS = []
for _m in ("rows_a", "rows_b", "rows_c", "rows_d", "rows_e"):
    try:
        ROWS += __import__(_m).ROWS
    except ImportError:
        pass
