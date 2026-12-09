"""Independent real-feature centroid validation; only counts/fingerprints leave memory."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
PROJECT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(PROJECT/'tools'),str(PROJECT/'tests/support')]
from feature_reader import FeatureReader
from feature_analysis_conditions import compose,load_geometry
from feature_analysis import reconstruct
import reference_reconstruction as legacy


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('feature',type=Path);p.add_argument('report',type=Path);p.add_argument('--geometry',type=Path);a=p.parse_args()
    if a.report.exists():p.error('Report already exists')
    conditions=compose();counters={};maximum=0.;events=samples=0
    mapping={'voltage':'A','voltage_squared':'A2','charge':'Q'}
    with FeatureReader(a.feature) as reader:
        pixels,geometry=load_geometry(reader.run,a.geometry)
        if pixels is None:p.error('Registered electrode geometry required')
        for data in reader.batches():
            samples+=1;events+=len(data['event_ids'])
            status=np.where((data['feature_status']==0)&~data['clipped']&~data['peak_at_window_edge'],'ok','invalid')
            qstatus=np.where(data['charge_status']==0,'ok',np.where(data['charge_status']==2,'below_threshold','invalid'))
            old=legacy.reconstruct(dict(amplitude_mv=data['peak_height_mv'],noise_mv=data['noise_mv'],
                    charge_mv_ns=data['charge_8mv_mv_ns'],status=status,charge_status=qstatus),pixels,8,0)
            reference={(x['n'],x['weight']):x for x in old}
            common={weight:np.logical_and.reduce([reference[n,weight]['valid'] for n in (2,3,4)]) for weight in ('A','A2','Q')}
            for after in reconstruct(data,pixels,conditions['selection'],conditions['reconstruction']):
                weight=mapping[after['condition']];before=reference[after['n'],weight]
                np.testing.assert_array_equal(before['valid'],after['valid']);np.testing.assert_array_equal(common[weight],after['common'])
                np.testing.assert_allclose(before['reco'],after['reco'],rtol=1e-12,atol=1e-10,equal_nan=True)
                finite=np.isfinite(before['reco'])&np.isfinite(after['reco'])
                if finite.any():maximum=max(maximum,float(np.abs(before['reco'][finite]-after['reco'][finite]).max()))
                counter=counters.setdefault(after['name'],dict(valid=0,common_valid=0))
                counter['valid']+=int(after['valid'].sum());counter['common_valid']+=int(after['common'].sum())
        report=dict(result='passed',input=str(reader.path),feature_uuid=reader.uuid,events=events,samples=samples,
                    methods=counters,max_coordinate_difference_um=maximum,conditions=conditions,geometry=geometry,
                    reference_source_sha256=hashlib.sha256(Path(legacy.__file__).read_bytes()).hexdigest(),
                    population='8 mV, no SNR cut; common events within each reconstruction condition')
    with a.report.open('x') as f:json.dump(report,f,ensure_ascii=False,indent=2,allow_nan=False);f.write('\n')
    print('PASS independent centroids:',events,'events; max difference',maximum,'um')


if __name__=='__main__':main()
