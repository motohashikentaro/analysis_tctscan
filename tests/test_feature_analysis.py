"""Acceptance tests for physical kernels, populations, figures and app/batch contracts."""
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import ROOT

PROJECT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(PROJECT/'tools'),str(PROJECT/'tests'),str(PROJECT/'tests/support')]
from test_feature_root import fixture,extract
from feature_reader import FeatureReader
from feature_analysis_conditions import compose
from feature_analysis import calculate,quality,reconstruct,stats,voltage_series,summarize
from analysis_methods import RECONSTRUCTIONS,voltage
from analyze_features import run_analysis,ids
from feature_plot_support import PlotWriter
from feature_timing_plots import draw_xy
from feature_distribution_plots import draw_intervals,draw_distances,draw_histograms
from feature_position_plots import draw_position
from matplotlib.collections import PolyCollection
import reference_reconstruction as reference


def data(heights):
    a=np.array(heights,dtype=float);shape=a.shape
    return dict(peak_height_mv=a,noise_mv=np.ones(shape),charge_8mv_mv_ns=np.maximum(a-8,0),
                feature_status=np.zeros(shape,int),cfd50_status=np.zeros(shape,int),cfd50_time_ns=np.full(shape,52.),
                charge_status=np.where(a>8,0,2),clipped=np.zeros(shape,bool),peak_at_window_edge=np.zeros(shape,bool),
                fit_status=np.full(shape,8),fit_chi2_ndf=np.full(shape,np.nan))


class MemoryReader:
    provenance={'all_input_events':True}
    def __init__(self,*batches):self.data=batches
    def batches(self,*args):yield from self.data


class CaptureWriter(PlotWriter):
    """Inspect actual artists before close, including the standalone replay path."""
    def _write(self,fig,axes,name,*args):
        self.descriptions[name]=[dict(
            zero=sum(line.get_linestyle()==':' and np.all(np.asarray(line.get_ydata())==0) for line in ax.lines),
            identity=sum(line.get_linestyle()=='--' and np.shape(line.get_xdata())==np.shape(line.get_ydata()) and
                         np.allclose(line.get_xdata(),line.get_ydata()) for line in ax.lines),
            voltage_reference=sum(line.get_linestyle()=='--' and np.all(np.asarray(line.get_xdata())==8) for line in ax.lines),
            bands=sum(isinstance(obj,PolyCollection) for obj in ax.collections),spans=len(ax.patches),
            text=[t.get_text() for t in ax.texts],aspect=ax.get_aspect(),x_range=ax.get_xlim(),y_range=ax.get_ylim(),scale=ax.get_yscale()) for ax in axes]


class Kernels(unittest.TestCase):
    def test_saved_mean_counts_are_per_sample_channel_and_quantity(self):
        d=data([[100,50,30,10],[90,40,20,5],[110,60,30,8]])
        d.update(sample_id=42,event_ids=np.array([0,2,5]),position=np.array([100.,0.,0.]))
        d['charge_status'][0,2]=3;d['charge_8mv_mv_ns'][0,2]=np.nan
        d['clipped'][0,3]=True
        records,v=summarize(MemoryReader(d),compose(selection='all_events'),None)
        self.assertEqual(v['mean_usage']['samples']['42'],dict(voltage=[3,3,3,3],charge=[3,3,2,3]))
        self.assertEqual(v['mean_usage']['totals'],v['mean_usage']['samples']['42'])
        self.assertEqual(v['sample_event_counts'],{'42':3});self.assertEqual(records[0]['event_bounds'],[0,5])
        self.assertFalse({'mean','charge_mean','event_ids','reco'}&set(v['mean_usage']['samples']['42']))

    def test_projection_weights_and_below_minimum_fraction(self):
        class Capture(PlotWriter):
            def save(self,fig,axes,name,*args,**kwargs):
                if name=='propagation_mean_projection.png':
                    np.testing.assert_allclose(axes[0].lines[0].get_ydata(),[53.])
                if name=='propagation_valid_fraction_xy.png':
                    np.testing.assert_allclose(axes[0].collections[0].get_array().compressed(),[1.,1.,.5])
                if name=='propagation_mean_xy.png':
                    self.valid_cells=axes[0].collections[0].get_array().count()
                import matplotlib.pyplot as plt
                plt.close(fig)
        records=[]
        for y,n,mean,total in [(0,20,52.,20),(1,200,54.,200),(2,1,100.,2)]:
            records.append(dict(position=[0,y,0],requested=total,leading=0,time=[dict(n=n,mean=mean) for _ in range(4)]))
        w=Capture(Path('.'),'synthetic',{})
        draw_xy(w,records,20,{},None,None,None)
        self.assertEqual(w.valid_cells,2)

    def test_zoom_density_uses_full_region_denominator(self):
        class Capture(PlotWriter):
            def save(self,fig,axes,name,*args,**kwargs):
                values=axes[2].patches[0].get_data().values
                np.testing.assert_allclose(values,[.1,.2])
                import matplotlib.pyplot as plt
                plt.close(fig)
        # Three of ten finite entries fall in two displayed bins of width 1.
        w=Capture(Path('.'),'synthetic',{})
        draw_intervals(w,{True:(np.array([0.,1.,2.]),np.array([[1,2]]),[0],[7])},[dict(label='Region',finite=10)],1)

    def test_default_selection_has_no_snr_cut(self):
        d=data([[7.999,8,9,10]]);d['noise_mv'][:]=np.nan
        accepted=quality(d,compose()['selection'])=='ok'
        np.testing.assert_array_equal(accepted,[[False,True,True,True]])
        d['clipped'][0,1]=True;d['peak_at_window_edge'][0,2]=True
        np.testing.assert_array_equal(quality(d,compose()['selection'])=='ok',[[False,False,False,True]])
        np.testing.assert_array_equal(quality(d,compose(selection='all_events')['selection'])=='ok',np.ones((1,4),bool))

    def test_centroid_closed_forms_and_weak_channels(self):
        d=data([[10,9,5,1]]);pixels=np.array([[0,0],[100,0],[200,100],[300,100]],float);c=compose()
        results=reconstruct(d,pixels,c['selection'],c['reconstruction'])
        for r in results:
            n=r['n'];a=d['peak_height_mv'][0,:n]
            weights={'voltage':a,'voltage_squared':a*a,'charge':np.maximum(a-8,0)}[r['condition']]
            expected=np.array([sum(w*pixels[i,axis] for i,w in enumerate(weights))/sum(weights) for axis in (0,1)])
            self.assertTrue(r['valid'][0]);np.testing.assert_allclose(r['reco'][0],expected,rtol=0,atol=1e-12)
        self.assertTrue(all(r['valid'][0] for r in results))

    def test_common_population_is_local_to_condition(self):
        d=data([[20,15,12,10],[20,15,12,10]])
        d['charge_status'][1,3]=3;d['charge_8mv_mv_ns'][1,3]=np.nan
        c=compose();r=reconstruct(d,np.column_stack((np.arange(4)*500,np.zeros(4))),c['selection'],c['reconstruction'])
        for method in r:
            np.testing.assert_array_equal(method['common'],[True,False] if method['condition']=='charge' else [True,True])
            if method['condition']=='charge' and method['n']==2:self.assertTrue(method['valid'][1])

    def test_negative_amplitude_and_unknown_axis(self):
        d=data([[20,15,10,-1]]);c=compose()
        pixels=np.column_stack((np.arange(4)*500,np.full(4,np.nan)))
        results=reconstruct(d,pixels,c['selection'],c['reconstruction'])
        for r in results:
            self.assertEqual(r['valid'][0],r['n']<4)
            self.assertTrue(np.isnan(r['reco'][0,1]))

    def test_zero_charge_is_not_computation_failure(self):
        d=data([[8,7,6,5]]);c=compose();r=reconstruct(d,np.column_stack((np.arange(4),np.zeros(4))),c['selection'],c['reconstruction'])
        self.assertTrue(all(x['valid'][0] for x in r if x['condition']!='charge'))
        self.assertTrue(all(not x['valid'][0] for x in r if x['condition']=='charge'))

    def test_means_and_cumulative_ranks(self):
        d=data([[10,8,6,4],[20,12,10,6]]);d['clipped'][0,0]=True
        d['charge_8mv_mv_ns']=np.array([[1,2,3,4],[3,4,5,6]],float);d['charge_status'][:]=0
        r=calculate(d,compose());np.testing.assert_equal(r['mean'],[15,10,8,5])
        np.testing.assert_equal(voltage_series([r['mean']])[0],[15,10,8,5,15,25,33,38])
        np.testing.assert_equal(voltage_series([r['mean']],[r['charge_mean']])[0],[2,3,4,5,2,5,9,14])
        bad=np.array([[np.nan,10,8,5]])
        self.assertTrue(np.isnan(voltage_series(bad)[0,5:]).all())

    def test_independent_legacy_kernel(self):
        d=data([[100,70,30,10],[8,5,2,1],[10,30,80,15]])
        d['clipped'][1,2]=True;c=compose();pixels=np.array([[0,0],[500,0],[0,500],[500,500]],float)
        old=dict(amplitude_mv=d['peak_height_mv'],noise_mv=d['noise_mv'],charge_mv_ns=d['charge_8mv_mv_ns'],
                 status=np.where(d['clipped']|d['peak_at_window_edge'],'bad','ok'),
                 charge_status=np.where(d['charge_status']==2,'below_threshold','ok'))
        expected={(r['n'],r['weight']):r for r in reference.reconstruct(old,pixels,8,0)}
        for r in reconstruct(d,pixels,c['selection'],c['reconstruction']):
            weight={'voltage':'A','voltage_squared':'A2','charge':'Q'}[r['condition']];e=expected[r['n'],weight]
            np.testing.assert_equal(r['valid'],e['valid']);np.testing.assert_allclose(r['reco'][r['valid']],e['reco'][e['valid']],rtol=0,atol=1e-12)

    def test_statistics_are_sample_widths(self):
        s=stats([1,3]);self.assertAlmostEqual(s['stddev'],np.sqrt(2));self.assertAlmostEqual(s['stderr'],1)
        self.assertAlmostEqual(s['rms'],np.sqrt(5));self.assertIsNone(stats([1])['stddev'])

    def test_condition_extension_does_not_change_defaults(self):
        with tempfile.TemporaryDirectory(dir=PROJECT/'build') as temp:
            p=Path(temp)/'registry.json';registry=json.loads((PROJECT/'config/feature_analysis_conditions.json').read_text())
            registry['reconstruction']['future']={'function':'voltage','version':1,'label':'Future','parameters':{}}
            p.write_text(json.dumps(registry));self.assertEqual([r['name'] for r in compose(p)['reconstruction']],['voltage','voltage_squared','charge'])
            selected=compose(p,reconstruction=['future']);self.assertEqual(selected['reconstruction'][0]['name'],'future')
            def alternate(d,pixels,selected):
                value=voltage(d,pixels,selected);value['reco'][:,0]+=123.;return value
            RECONSTRUCTIONS['alternate']=alternate
            try:
                registry['reconstruction']['future']['function']='alternate';p.write_text(json.dumps(registry))
                c=compose(p,reconstruction=['future']);d=data([[20,15,12,10]]);pixels=np.column_stack((np.zeros(4),np.zeros(4)))
                r=reconstruct(d,pixels,c['selection'],c['reconstruction']);self.assertEqual([x['n'] for x in r],[2,3,4])
                self.assertTrue(all(x['reco'][0,0]==123 for x in r))
            finally:del RECONSTRUCTIONS['alternate']


class PlotContext(unittest.TestCase):
    def test_position_reference_lines_and_aspect_survive_individual_output(self):
        d=data([[100,50,30,10],[90,40,20,5],[110,60,30,8]])
        d.update(sample_id=42,event_ids=np.arange(3),position=np.array([100.,0.,0.]))
        c=compose(reconstruction=['voltage']);pixels=np.column_stack((np.arange(4)*500,np.full(4,np.nan)))
        records,_=summarize(MemoryReader(d),c,pixels);event_data={}
        for r in reconstruct(d,pixels,c['selection'],c['reconstruction']):
            for pop in ('method_valid','common'):
                mask=r['valid'] if pop=='method_valid' else r['common']
                event_data['voltage',pop,r['n']]=[np.column_stack((np.full(mask.sum(),100.),r['reco'][mask,0]))]
        w=CaptureWriter(Path('.'),'test',dict(individual_plots=True,dpi=50))
        draw_position(w,records,c['reconstruction'],[0],0,False,1,event_data,None)
        for name,panels in w.descriptions.items():
            if '_bias' in name:self.assertTrue(all(p['zero']==1 for p in panels),name)
            if '_reconstruction' in name:
                self.assertTrue(all(p['identity']==1 and p['aspect']==1 for p in panels),name)
        self.assertEqual(w.descriptions['voltage_common_x_reconstruction__panel1_2_ch.png'][0]['text'],['Successful=3/3\nPlotted=3'])

    def test_individual_distance_profiles_keep_percentiles_and_electrode_spans(self):
        values={key:{-10.:[np.array([1.,2.,9.])],10.:[np.array([2.,3.,8.])]} for key in ('height','charge')}
        w=CaptureWriter(Path('.'),'test',dict(individual_plots=True,dpi=50))
        draw_distances(w,values,0.,100.,1,0)
        for suffix in ('signed','absolute'):
            original=w.descriptions[f'C1_distance_{suffix}.png']
            self.assertEqual([p['bands'] for p in original],[0,1,0,1])
            for panel in (2,4):
                for name in ('Mean','Median'):
                    p=w.descriptions[f'C1_distance_{suffix}__panel{panel}_{name}.png'][0]
                    self.assertEqual(p['bands'],1);self.assertEqual(p['spans'],1)
                    np.testing.assert_allclose(p['x_range'],original[panel-1]['x_range'])
                    np.testing.assert_allclose(p['y_range'],original[panel-1]['y_range'])

    def test_individual_histograms_keep_threshold_overflow_text_and_log_scale(self):
        counts=np.array([[1,1],[1,1],[0,2],[0,2]])
        w=CaptureWriter(Path('.'),'test',dict(individual_plots=True,dpi=50))
        draw_histograms(w,{('height',True):(np.array([0.,8.,16.]),counts,np.zeros(4,int),np.ones(4,int))},{'height':np.full(4,3)})
        p=w.descriptions['voltage_histogram_zoom__panel5_C1.png'][0]
        self.assertEqual(p['voltage_reference'],1);self.assertEqual(p['text'],['Under=0\nOver=1'])
        self.assertEqual(p['scale'],'log')


class Apps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp=tempfile.TemporaryDirectory(prefix='phase4_acceptance_',dir=PROJECT/'build');cls.path=Path(cls.temp.name)
        for stem,mode in [('raw','normal'),('xy_raw','xy'),('invalid_raw','invalid_value')]:
            options=dict(heights=(100,50,30,10),clipped_channel=None) if mode=='xy' else {}
            fixture(cls.path/(stem+'.root'),mode,**options);extract(cls.path/(stem+'.root'),cls.path/(stem+'_features.root'))
        cfg=json.loads((PROJECT/'config/feature_analysis_conditions.json').read_text());cfg['min_valid']=1;cfg['plot_defaults']={'bins':8,'dpi':50}
        cls.registry=cls.path/'registry.json';cls.registry.write_text(json.dumps(cfg))
        cls.geometry=cls.path/'geometry.json';cls.geometry.write_text(json.dumps(dict(run='raw',electrodes=[
            dict(channel=i+1,x_um=(i%2)*500,y_um=(i//2)*500) for i in range(4)])))
        cls.xy_geometry=cls.path/'xy_geometry.json';g=json.loads(cls.geometry.read_text());g['run']='xy_raw';cls.xy_geometry.write_text(json.dumps(g))
        cls.bands=cls.path/'bands.csv';cls.bands.write_text('axis,center_um,width_um,role,channel,label\n'+''.join(
            f'X,{i*500},100,readout,{i+1},C{i+1}\n' for i in range(4)))

    @classmethod
    def tearDownClass(cls):cls.temp.cleanup()

    def command(self,args,success=True):
        r=subprocess.run([str(a) for a in args],cwd=PROJECT,text=True,capture_output=True)
        self.assertEqual(r.returncode==0,success,r.stdout+r.stderr);return r

    def invoke(self,name,stem=None,xy=False,extra=()):
        output=self.path/(stem or self._testMethodName)
        self.command([PROJECT/'bin'/name,self.path/('xy_raw_features.root' if xy else 'raw_features.root'),
                      '--output-dir',output,'--conditions-file',self.registry,*extra])
        return output

    def catalog(self,path):return json.loads((path/'.internal/plot_descriptions.json').read_text())['plots']

    def test_reader_selection_and_metadata_mode(self):
        with FeatureReader(self.path/'raw_features.root') as reader:
            batches=list(reader.batches());self.assertEqual([r['sample_id'] for r in batches],[42,84])
            self.assertEqual(len(list(reader.batches([42],[0,2]))[0]['event_ids']),2)
            for sid,eid in [([99],None),([42],[99]),([42],[0,0])]:
                with self.assertRaises(ValueError):list(reader.batches(sid,eid))
        with FeatureReader(self.path/'raw_features.root',index_events=False) as reader:self.assertEqual(len(reader.samples),2)
        self.assertEqual(ids('0,2:4'),[0,2,3,4]);self.assertIsNone(ids('all'))
        with self.assertRaises(ValueError):ids('1,1')

    def test_voltage_eight_series_and_charge(self):
        out=self.invoke('scan_amplitude',extra=['--annotations']);plots=self.catalog(out)
        self.assertEqual(set(plots),{'amplitude_vs_x.png','charge_vs_x.png'})
        for p in plots.values():
            self.assertEqual(len(p['panels']),1);self.assertEqual(len(p['panels'][0]['series']),8)
            self.assertEqual(p['panels'][0]['y_range'][0],0)
            self.assertEqual([s['label'] for s in p['panels'][0]['series']][-4:],['Leading','Leading + subleading','Top3','Total'])
        self.assertEqual({p.suffix for p in out.iterdir() if p.is_file()},{'.png','.md'})
        self.assertTrue(all(s['entries_unit']=='points' for p in plots.values() for s in p['panels'][0]['series']))
        annotation=' '.join(plots['amplitude_vs_x.png']['annotation'])
        for text in ('Samples=2','Events=6','Z=','linear_cfd50_v1','baseline=','signal=','Q threshold=8','C1=6'):
            self.assertIn(text,annotation)

    def test_counts_and_region_failures_reach_json_and_human_reports(self):
        out=self.path/'invalid_counts'
        self.command([PROJECT/'bin/electrode_voltage_overlay',self.path/'invalid_raw_features.root','--output-dir',out,
                      '--conditions-file',self.registry,'--electrodes',self.bands])
        v=json.loads((out/'.internal/validation.json').read_text());r=v['regions'][1]
        self.assertEqual(v['mean_usage']['samples']['42']['voltage'],[2,3,3,3])
        self.assertEqual(v['mean_usage']['samples']['42']['charge'],[2,3,3,3])
        self.assertEqual([r[k] for k in ('samples','requested','finite','invalid','rejected')],[2,6,4,2,0])
        self.assertEqual((r['lower_um'],r['upper_um']),(0,500))
        for region in v['regions']:self.assertEqual(region['requested'],region['finite']+region['invalid']+region['rejected'])
        for name in ('PLOT.md','CONDITIONS.md'):
            human=(out/name).read_text();self.assertIn('平均に使用したイベント数',human);self.assertIn('領域別の使用数',human)
            self.assertIn('| 2 | 6 | 4 | 2 | 0 |',human)
        human=(out/'PLOT.md').read_text();self.assertIn('| 42 | 3 | 2, 3, 3, 3 | 2, 3, 3, 3 |',human)
        self.assertFalse(any(p.suffix in ('.csv','.root') for p in out.rglob('*') if p.is_file()))

    def test_region_selection_rejection_is_separate_from_computation_failure(self):
        out=self.path/'rejected_counts'
        self.command([PROJECT/'bin/electrode_voltage_overlay',self.path/'invalid_raw_features.root','--output-dir',out,
                      '--conditions-file',self.registry,'--electrodes',self.bands,'--channel','2','--selection','amplitude8'])
        v=json.loads((out/'.internal/validation.json').read_text());r=v['regions'][1]
        self.assertEqual([r[k] for k in ('samples','requested','finite','invalid','rejected')],[2,6,0,0,6])

    def test_timing_scan_layout_and_errors(self):
        out=self.invoke('propagation_scan');plots=self.catalog(out)
        self.assertEqual(len(plots),2)
        for p in plots.values():
            self.assertEqual(len(p['panels']),2)
            self.assertTrue(all(len(a['series'])==4 for a in p['panels']))
            self.assertTrue(all(a['error_bars']=='standard error' for a in p['panels']))

    def test_xy_voltage_is_spatial_summary(self):
        out=self.invoke('scan_xy_maps',xy=True);plots=self.catalog(out)
        self.assertEqual(set(plots),{'amplitude_maps_xy.png','charge_maps_xy.png','channel_maps_xy.png'})
        self.assertEqual(len(plots['amplitude_maps_xy.png']['panels']),5)
        self.assertEqual(len(plots['channel_maps_xy.png']['panels']),2)
        self.assertTrue(all(p['operation']=='sample_map' for p in plots.values()))

    def test_xy_timing_maps_projections_and_event_counts(self):
        out=self.invoke('propagation_xy_maps',xy=True);plots=self.catalog(out)
        self.assertEqual(set(plots),{'propagation_mean_xy.png','propagation_valid_fraction_xy.png','propagation_mean_projection.png',
                                    'propagation_vs_x.png','propagation_vs_y.png','propagation_vs_voltage.png'})
        self.assertEqual(len(plots['propagation_mean_xy.png']['panels']),5)
        self.assertEqual(len(plots['propagation_mean_projection.png']['panels']),2)
        v=json.loads((out/'.internal/validation.json').read_text())
        total=sum(x['valid'] for x in v['time'].values())
        for key in ('x','y','voltage'):
            panels=plots[f'propagation_vs_{key}.png']['panels'];counts=[sum(s['entries'] for s in a['series']) for a in panels]
            self.assertEqual(len(counts),6);self.assertEqual(counts[5],sum(counts[:4]));self.assertEqual(counts[5],total)

    def test_histogram_and_distance_statistics(self):
        out=self.invoke('threshold_histograms',extra=['--electrodes',self.bands]);plots=self.catalog(out)
        self.assertEqual(len(plots),6)
        for name in ('voltage_histogram.png','charge_histogram.png'):
            self.assertEqual(len(plots[name]['panels']),8)
        for suffix in ('signed','absolute'):
            p=plots[f'C1_distance_{suffix}.png'];self.assertEqual(len(p['panels']),4)
            self.assertEqual([s['label'] for s in p['panels'][1]['series']],['Mean','Median'])
            self.assertEqual(p['panels'][3]['y_range'][0],0)
        self.assertFalse(list(out.glob('*.csv')))

    def test_intervals_voltage_only(self):
        out=self.invoke('electrode_voltage_overlay',extra=['--electrodes',self.bands]);plots=self.catalog(out)
        self.assertEqual(set(plots),{'C1_voltage_overlay.png','C1_voltage_overlay_zoom.png'})
        self.assertTrue(all(len(p['panels'])==4 for p in plots.values()))
        self.assertIn('including outside zoom',plots['C1_voltage_overlay_zoom.png']['notes'])

    def test_reconstruction_xy_and_condition_local_groups(self):
        out=self.invoke('position_reconstruction',xy=True,extra=['--geometry',self.xy_geometry,'--reconstruction','voltage'])
        plots=self.catalog(out)
        self.assertEqual(len(plots),36)
        for pop in ('method_valid','common'):
            p=plots[f'voltage_{pop}_reconstruction_xy.png'];self.assertEqual(len(p['panels']),3)
            self.assertTrue(all(a['x_axis']=='Reconstructed X [um]' and a['y_axis']=='Reconstructed Y [um]' for a in p['panels']))
            self.assertEqual([a['series'][0]['entries'] for a in p['panels']],[6,6,6])
        self.assertFalse(any('reconstruction_x.png' in n or 'reconstruction_y.png' in n for n in plots))
        self.assertFalse(any(p.suffix in ('.csv','.root') for p in out.rglob('*') if p.is_file()))

    def test_individual_plots_and_signed_range_option(self):
        out=self.invoke('scan_amplitude',extra=['--individual-plots','--x-range','-2:100'])
        plots=self.catalog(out);self.assertEqual(len(plots),18)
        for p in plots.values():self.assertEqual(p['panels'][0]['x_range'],[-2,100])

    def test_raw_input_and_integrated_mode_rejected(self):
        self.command([PROJECT/'bin/scan_amplitude',self.path/'raw.root','--tag','invalid'],success=False)
        self.command([sys.executable,PROJECT/'tools/analyze_features.py',self.path/'raw_features.root','--analysis','xy_analysis','--tag','invalid'],success=False)

    def test_geometry_check_preserves_old_outputs(self):
        out=self.path/self._testMethodName
        self.command([sys.executable,PROJECT/'tools/check_scan_geometry.py',self.path/'xy_raw_features.root','--output-dir',out])
        self.assertTrue((out/'geometry_summary.csv').is_file());self.assertEqual(len(list(out.glob('*_geometry.png'))),1)
        self.assertFalse((out/'sample_positions.png').exists())

    def test_average_png_only_and_required_samples(self):
        out=self.path/self._testMethodName
        self.command([PROJECT/'bin/average_waveforms',self.path/'raw.root','--samples','42','--events','0,2',
                      '--x-range','48:57','--y-range','-200:20','--output-dir',out])
        self.assertEqual(len(list((out/'waveforms').glob('*.png'))),1)
        self.assertFalse(any(p.suffix in ('.root','.csv') for p in out.rglob('*') if p.is_file()))
        meta=self.catalog(out);self.assertEqual(meta['waveforms/sample_00042.png']['x_range'],[48,57])
        self.command([PROJECT/'bin/average_waveforms',self.path/'raw.root','--output-dir',self.path/'no_samples'],success=False)

    def test_same_tag_resume_different_tag_and_conflict(self):
        inp=self.path/'batch_inputs';inp.mkdir();(inp/'raw.root').symlink_to(self.path/'raw_features.root')
        result=self.path/'batch_results'
        command=[sys.executable,PROJECT/'tools/analyze_all_runs.py','--input-dir',inp,'--results-dir',result,
                 '--conditions-file',self.registry,'--analyses','scan_amplitude','propagation_scan','--jobs','2']
        self.command(command+['--tag','A'])
        pngs=list(result.glob('raw/*/A/*.png'));before={str(p):(p.stat().st_mtime_ns,hashlib.sha256(p.read_bytes()).hexdigest()) for p in pngs}
        self.command(command+['--tag','A']);state=json.loads((result/'all_runs/A/.internal/status.json').read_text())
        self.assertTrue(all(t['status']=='skipped_complete' for t in state['tasks']))
        self.assertEqual(before,{str(p):(p.stat().st_mtime_ns,hashlib.sha256(p.read_bytes()).hexdigest()) for p in pngs})
        self.command(command+['--tag','B']);self.assertEqual(len(list(result.glob('raw/*/B/*.png'))),4)
        original=self.registry.read_text()
        try:
            cfg=json.loads(original);cfg['min_valid']=2;self.registry.write_text(json.dumps(cfg))
            self.command(command+['--tag','A'],success=False)
        finally:self.registry.write_text(original)

    def test_batch_failure_does_not_stop_other_app(self):
        inp=self.path/'failed_batch_inputs';inp.mkdir();(inp/'raw.root').symlink_to(self.path/'raw_features.root')
        out=self.path/'failed_batch_results'
        self.command([sys.executable,PROJECT/'tools/analyze_all_runs.py','--input-dir',inp,'--results-dir',out,'--tag','fail',
                      '--conditions-file',self.registry,'--analyses','scan_xy_maps','scan_amplitude','--jobs','2'],success=False)
        state=json.loads((out/'all_runs/fail/.internal/status.json').read_text());status={t['analysis']:t['status'] for t in state['tasks']}
        self.assertEqual(status,{'scan_xy_maps':'failed','scan_amplitude':'complete'})


if __name__=='__main__':unittest.main(verbosity=2)
