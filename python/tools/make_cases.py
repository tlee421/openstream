"""Build python/validation/cases.json and the obstruction model variants file.

Run from the openstream repository root.
"""
import json
import re

base = open('python/validation/inputs/_mfvals.txt').read()


def variant(newid, changes):
    t = base.replace('> MFVALS', '> ' + newid)
    for k, v in changes.items():
        pat = re.compile(r'^(%s\s*!.*?>\s*).*$' % k, re.M)
        if pat.search(t):
            t = pat.sub(lambda m: m.group(1) + v, t)
        else:
            t = t.replace('\nEND', '\n%-10s ! %-63s> %s\nEND' % (k, '', v))
    return t


blocks = [
    variant('OBS_EMPIRICAL', {'DRYWAKEWIDTH': 'EMPIRICAL'}),
    variant('OBS_TWOTRACK', {'DRYWAKEWIDTH': 'TWOTRACK'}),
    variant('OBS_OBSWIDTH', {'WAKEWIDTH': 'OBSWIDTH', 'OBSWSPLIT': 'COEFFICIENT', 'DRYWAKEWIDTH': 'TWOTRACK'}),
    variant('OBS_NNODESWAKE', {'NNODESWAKE': '80', 'DRYWAKEWIDTH': 'TWOTRACK'}),
    variant('OBS_LINEAR', {'VELPROFILE': 'LINEAR', 'MOMENTFILM': 'EQUILIBRIUMS', 'DRYWAKEWIDTH': 'TWOTRACK'}),
    variant('OBS_MESHRECT', {'MNODEHT': '125', 'NNODEHT': '41', 'DRYWAKEWIDTH': 'TWOTRACK'}),
]
open('python/validation/inputs/models_obs_variants.inp', 'w').write('\n\n'.join(blocks) + '\n')

I = 'inputs/'
V = 'python/validation/inputs/'
cases = []


def add(name, solver, model, options='DEFAULT', geom='TUTORIAL1', bc='tutorial1.inp', modelsFile=I + 'models.inp', obs=''):
    cases.append(dict(name=name, solver=solver, modelsFile=modelsFile, modelID=model, optionsID=options,
                      geometryID=geom, bcFile=I + bc, obsID=obs))


add('mix_T1', 'MIXTURE', 'TUTORIAL1')
for s in 'ABCDEFG':
    add('mix_T2' + s, 'MIXTURE', 'TUTORIAL2' + s)
    add('mix_T2' + s + '_tr', 'MIXTURE', 'TUTORIAL2' + s, bc='tutorial2_transient.inp')
for s in 'ABC':
    add('mix_T8' + s, 'MIXTURE', 'TUTORIAL8' + s)
add('mix_T8E_tr', 'MIXTURE', 'TUTORIAL1', options='TUTORIAL8E', bc='tutorial2_transient.inp')
add('mix_T8F_tr', 'MIXTURE', 'TUTORIAL1', options='TUTORIAL8F', bc='tutorial2_transient.inp')
for s in 'AB':
    add('twf_T3' + s, 'TWOFLUID', 'TUTORIAL3' + s)
    add('twf_T3' + s + '_tr', 'TWOFLUID', 'TUTORIAL3' + s, bc='tutorial2_transient.inp')
for s in 'ABCDEF':
    add('tf_T4' + s, 'THREEFIELD', 'TUTORIAL4' + s)
add('tf_T4A_tr', 'THREEFIELD', 'TUTORIAL4A', bc='tutorial2_transient.inp')
for s in 'ABCDE':
    add('ff_T5' + s, 'FOURFIELD', 'TUTORIAL5' + s)
add('ff_T5A_tr', 'FOURFIELD', 'TUTORIAL5A', bc='tutorial2_transient.inp')
add('tf_T1_tr', 'THREEFIELD', 'TUTORIAL1', bc='tutorial2_transient.inp')
add('tf_crossflow', 'THREEFIELD', 'TUTORIAL1', geom='CROSSFLOWTEST', bc='crossflowtest.inp')
add('mix_crossflow', 'MIXTURE', 'TUTORIAL1', geom='CROSSFLOWTEST', bc='crossflowtest.inp')
add('tf_mfval_preobs', 'THREEFIELD', 'MFVALS', geom='MFVAL_pre_obs', bc='bc_mfval_pre_obs.inp')
add('ff_mfval_preobs', 'FOURFIELD', 'MFVALS', geom='MFVAL_pre_obs', bc='bc_mfval_pre_obs.inp')
add('tf_mfval_regime3', 'THREEFIELD', 'MFVALS', geom='MFVAL_dev', bc='bc_Regime3_c.inp')
for v in ['OBS_EMPIRICAL', 'OBS_TWOTRACK', 'OBS_OBSWIDTH', 'OBS_NNODESWAKE', 'OBS_LINEAR']:
    add('obs_' + v[4:].lower(), 'OBSTRUCTION', v, options='OBS', geom='MFVAL_obs', bc='bc_mfval_obs.inp',
        modelsFile=V + 'models_obs_variants.inp', obs='LARGEOBS')
add('obs_meshrect', 'OBSTRUCTION', 'OBS_MESHRECT', options='OBS', geom='MFVAL_obs', bc='bc_mfval_obs.inp',
    modelsFile=V + 'models_obs_variants.inp', obs='LARGEOBS')
# 87.5 kW (crossflowtest.inp) dries the wave out on the heated walls, where the
# wave-frequency equation is ill-conditioned (U -> 0); 50 kW keeps a film on every wall.
cases.append(dict(name='ff_crossflow', solver='FOURFIELD', modelsFile=I + 'models.inp', modelID='TUTORIAL5A',
                  optionsID='DEFAULT', geometryID='CROSSFLOWTEST', bcFile=V + 'crossflow_ff.inp', obsID=''))
add('obs_rod', 'OBSTRUCTION', 'OBS_TWOTRACK', options='OBS', geom='MFVAL_obs', bc='bc_mfval_obs.inp',
    modelsFile=V + 'models_obs_variants.inp', obs='ROD')
json.dump(cases, open('python/validation/cases.json', 'w'), indent=1)
print(len(cases), 'cases')
