"""Round 2, step 6: vet round-2 targets: SIMBAD (CfA mirror), Gaia DR4 variability flags/class, Gaia neighbours within 10"."""
import pandas as pd, sys, importlib.util
from astroquery.gaia import Gaia
spec = importlib.util.spec_from_file_location('v', '../04_vet.py'); v = importlib.util.module_from_spec(spec); spec.loader.exec_module(v)
t = pd.concat([pd.read_csv(f) for f in ['targets_round1.csv', 'targets_round2.csv']]).drop_duplicates('source_id')
s = v.simbad(t.source_id.tolist())
ids = ','.join(map(str, t.source_id))
f = Gaia.launch_job(f"SELECT source_id, phot_variable_flag AS var4, phot_variable_best_class AS var4_class, non_single_star AS nss4 FROM gaiadr4.all_source_flags WHERE source_id IN ({ids})").get_results().to_pandas()
c = Gaia.launch_job(f"SELECT source_id, classifier_best_class_name AS vclass, classifier_best_class_prob AS vprob FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids})").get_results().to_pandas()
t = t.merge(s, on='source_id', how='left').merge(f, on='source_id', how='left').merge(c.drop_duplicates('source_id'), on='source_id', how='left')
nb = []
for _, r in t.iterrows():
    try: n, d = v.gaia_neigh(r.ra, r.dec, r.source_id)
    except Exception as e: n, d = -1, ''
    nb.append(d)
t['gaia_nb_nearest'] = nb
t.to_csv('targets_vetted.csv', index=False)
print(t[['source_id','set','main_id','otypes','sp_type','var4','var4_class','vclass','vprob','gaia_nb_nearest']].to_string())
