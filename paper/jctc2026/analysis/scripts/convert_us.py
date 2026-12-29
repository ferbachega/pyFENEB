"""Map text outputs of the 1D campaign to EasyHybrid USRun directories for ehctl us_check."""
import numpy as np,json,pickle,sys
from pathlib import Path
from types import SimpleNamespace
base=Path(sys.argv[1])
for cfg in sorted([Path('data/replicas/pm6_80157/us.json'),*Path('data/umbrella').rglob('us.json'),*Path('data/umbrella').rglob('config.json')]):
    c=json.loads(cfg.read_text())
    if 'windows' not in c:continue
    assert len(c['coords'])==1 and c['temperature']==300
    d=base/cfg.parent.name
    for i,(q,) in enumerate(c['windows']):
        src=cfg.parent/'windows'/f'w{i:04d}.dat'
        assert src.with_suffix('.done').exists()
        x=np.loadtxt(src)
        assert x.ndim==1 and np.isfinite(x).all()
        m=SimpleNamespace(lowEquilibriumValue=q,lowForceConstant=c['coords'][0]['k'])
        folder=d/'data_collection'/f'window{i}.ptRes'
        folder.mkdir(exist_ok=True,parents=True)
        for name,v in [('header',dict(labels=['RC1'],restraintEnergyModels=[m])),('block0',x.tolist())]:
            (folder/(name+'.pkl')).write_bytes(pickle.dumps(v))
    (d/'output.log').write_text('Converted scalar data\n'+str({'MD_parm':{'temperature':300,'trajectory_frequency_dc_ptRes':c['save_every']}}))
