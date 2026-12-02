"""Assemble the reviewed minimal charged photon response at the shared reference."""
from pathlib import Path
import hashlib,json,math
HERE=Path(__file__).resolve().parent
names={'gauge':'PHOTON_GAUGE_MATCHING_2026-09-08_RESULT.json',
       'fermion':'PHOTON_FERMION_MATCHING_2026-09-08_RESULT.json',
       'vacuum':'PHOTON_VACUUM_MATCHING_2026-09-08_RESULT.json'}
data={k:json.loads((HERE/v).read_text()) for k,v in names.items()}
g,f,v=data['gauge'],data['fermion'],data['vacuum']
assert all(g['checks'].values()) and all(f['checks'].values())
assert all(v['exact_and_numeric_controls'].values())
rows=[]
for r in g['momentum_rows']:
    q=r['Q_E_L0'];key=str(q)
    if key in f.get('momentum_table',{}):
        ff=f['momentum_table'][key]['DeltaZ']
    elif q==.1:ff=f['total']['DeltaZ_QE0p1L0']
    else:continue
    gg=r['delta_Z_gauge_64']
    rows.append({'Q_E_L0':q,'gauge':gg,'fermion':ff,'sum':gg+ff})
radius={h:val+f['fixed_parameter_radius_derivative_at_QE0p1L0'][h]
        for h,val in g['fixed_parameter_radius_derivative_at_QE0p1L0'].items()}
out={'status':'PASS_ASSEMBLED_REVIEWED_COMPONENTS','shared_reference':{'b':1,'theta_star':1,'w_star':'cos(1)','Q_E_L0_for_primary_point':.1,'empirical_fit':False,'base':'zero-base-image/R4','scheme':'background Feynman minimal charged one-loop coefficient, momentum subtraction'},
     'momentum_curve':rows,
     'slope_wrt_QE_squared_L0_squared':g['DeltaZ_derivative_wrt_QE_squared']+float(f['total']['DeltaZ_derivative_wrt_QE_squared_L0_units']),
     'fixed_parameter_radius_derivative_of_subtracted_response':radius,
     'minimal_relative_angular_zero_momentum_shift':g['relative_zero_momentum_gauge_shift']+float(f['total']['relative_Thomson_DeltaZ_theta1_vs_pi_over2']),
     'not_full_offshell_scalar_vertex':True,
     'required_absolute_Thomson_shift_at_b1':137.035999177/(4*math.pi)-17/3,
     'absolute_matching_computed':False,'observed_vacuum_solved':False,
     'vacuum_zero_base_graph_winding':v['zero_base_image'],
     'finite_torus_graph_winding':v['finite_torus'],
     'input_sha256':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in names.values()},
     'scope':'No spectral truncation in photon components; ordinary numerical quadrature/rounding, not certified arithmetic. Finite F² and higher-derivative matching, other loops and full stationary gravitational/profile equations remain.'}
(HERE/'PHOTON_MATCHING_ASSEMBLY_2026-09-08.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
