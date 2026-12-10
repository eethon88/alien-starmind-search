"""Retry Gaia DR4 epoch photometry download (DataLink) for top candidates; log result."""
import sys, os
from astroquery.gaia import Gaia
ids = sys.argv[1:] or ['2536139400439072384','4498941035267186304','4755745925980823680','21174364863552000']
os.makedirs('dr4_epoch', exist_ok=True)
try:
    r = Gaia.load_data(ids=ids, data_release='Gaia DR4', retrieval_type='EPOCH_PHOTOMETRY', data_structure='DATAMODEL_STANDARD', format='csv', output_file='dr4_epoch/epoch.zip', verbose=False)
    print('OK', list(r.keys()) if isinstance(r, dict) else r)
except Exception as e:
    print('FAIL', type(e).__name__, str(e)[:300])
