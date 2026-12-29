"""How data/gaia_visits.csv was made from the raw DR4 epoch astrometry. Needs the public package gaiamock (OpenOrbit authors).
usage: python reduce_positions.py > visits.csv"""
import csv, sys
import numpy as np
from gaiamock.dr4.epochs import reduce_epoch_astrometry
from gaiamock.dr4.uncertainties import epoch_error_scale

csv.field_size_limit(10**9)
empty = lambda x: x.strip().lower() in ("", "null", "nan")
flag = lambda x: None if empty(x) else x.strip().lower() == "true"
num = lambda x: np.nan if empty(x) else float(x)
whole = lambda x: None if empty(x) else int(float(x))
array = lambda x, kind: [kind(v) for v in x.strip("()").split(",")]
visits = []
for r in csv.DictReader(open("data/gaia_epoch_astrometry_raw.csv")):
    q = dict(transit_id=r["transit_id"], blended=flag(r["blended"]), multipeak=flag(r["multipeak"]),
             parallax_factor_al=num(r["parallax_factor_al"]), obs_time_bary_corr=num(r["obs_time_bary_corr"]))
    q["used_by_agis_al"] = np.array(array(r["used_by_agis_al"], flag), object)
    q["ccd_proc_flags"] = np.array(array(r["ccd_proc_flags"], whole), object)
    for k in ("centroid_pos_al", "centroid_pos_error_al", "obs_time_tcb", "scan_pos_angle"):
        q[k] = np.array(array(r[k], num))
    if len(q["centroid_pos_al"]) == 10:
        visits.append(q)
d = reduce_epoch_astrometry(visits)
scale = float(epoch_error_scale(9.433, 0.4555))      # G magnitude and color of SZ Lyn
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["transit_id", "time_yr", "scan_angle_rad", "parallax_factor", "position_mas", "error_mas"])
for i, a, b, c, x, s in zip(d["transit_id"], d["t_ast_yr"], d["psi"], d["plx_factor"], d["ast_obs"], d["ast_err"]):
    out.writerow([i, *("%.7f" % z for z in (a, b, c)), "%.5f" % x, "%.5f" % (s * scale)])
