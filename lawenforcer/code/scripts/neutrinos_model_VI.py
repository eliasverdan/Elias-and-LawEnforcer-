"""Side-effect-free shared I/O and declared inputs for pass VI."""
from repair_model_V import *
MARK='(Results follow below; nothing above this line was edited after the run.)'

def baseline():
    paths={}
    for filename,key in [('repair_V_delivery_manifest.json','files'),('repair_V_baseline.json','historical_files')]:
        data=json.loads((O/filename).read_text(encoding='utf-8-sig'))
        for name,digest in data[key].items():
            assert sha(name)==digest, name
            paths[name]=digest
        paths[str(O/filename)]=sha(O/filename)
    # The V delivery log was correctly excluded from its own manifest.
    log=O/'repair_delivery_V_run1_output.txt'
    if log.exists(): paths[str(log)]=sha(log)
    note=ROOT/'RESULTS_2026-09-18_neutrinos_VI.md'
    prefix=note.read_text(encoding='utf-8-sig').split(MARK)[0]+MARK
    data={'frozen_prefix_sha256':hashlib.sha256(prefix.encode()).hexdigest(),'historical_files':paths}
    dump('neutrinos_VI_baseline.json',data)
    print('BASELINE_FILES',len(paths),'FROZEN_PREFIX_SHA256',data['frozen_prefix_sha256'])

def gauge(w):
    scalar=json.loads((O/'repair_V_scalar.json').read_text(encoding='utf-8'))
    threshold=scalar['four_heavy_bidoublet_masses_GeV'][0]
    g0=np.array([I['gY'],I['g2'],I['g3']])
    inv=1/g0**2-(np.array([41/6,-19/6,-7])*np.log(threshold/I['mu0'])+np.array([7,-3,-7])*np.log(w/threshold))/(8*np.pi**2)
    gY,gL,g4=1/np.sqrt(inv);gR=1/np.sqrt(1/gY**2-2/(3*g4**2));D=3*g4*g4+2*gR*gR
    delta=3*gR**4*w*w/(32*np.pi**2)*(np.log(gR*gR)+np.log(D)-2/3)
    slope=-3*gR**4*w*w/(8*np.pi**2);ref=I['mh']**2/2
    return dict(w_GeV=w,gY=gY,gL=gL,g4=g4,gR=gR,delta_mass2_GeV2=delta,log_scale_slope_GeV2=slope,threshold_ratio=abs(delta)/ref,slope_ratio=abs(slope)/ref)
