"""Transient accumulators and app-specific rendering, without an integrated analysis."""
import numpy as np
from feature_analysis import calculate
from feature_plot_support import PlotWriter,bounds,spatial_edges,kind_and_axis
from feature_voltage_plots import draw_voltage
from feature_timing_plots import draw_scan,draw_xy
from feature_position_plots import draw_position,POPS
from feature_distribution_plots import histogram_edges,draw_histograms,draw_distances,draw_intervals


class FeaturePlots:
    def __init__(self,directory,reader,conditions,records,pixels,analysis,geometry,channel=1,axis=None,mean_usage=None):
        self.reader,self.conditions,self.records,self.pixels,self.analysis=reader,conditions,records,pixels,analysis
        self.by_id={r['sample_id']:r for r in records}
        self.positions=np.array([r['position'] for r in records])
        self.kind,self.axis=kind_and_axis(np.array([s['position'] for s in reader.samples.values()]))
        self.xy=self.kind=='xy'
        if analysis in ('scan_amplitude','propagation_scan') and self.xy:raise ValueError('Use the XY app for an XY scan')
        if analysis in ('scan_xy_maps','propagation_xy_maps') and not self.xy:raise ValueError('XY app requires varying X and Y')
        context=dict(samples=len(records),events=sum(r['requested'] for r in records),
                     sample_bounds=[min(self.by_id),max(self.by_id)],
                     event_bounds=[min(r['event_bounds'][0] for r in records),max(r['event_bounds'][1] for r in records)],
                     z_bounds_um=[float(self.positions[:,2].min()),float(self.positions[:,2].max())],
                     extraction=reader.config,selection=conditions['selection'],mean_usage=mean_usage,
                     statistic_min_valid=conditions['min_valid'] if analysis in ('propagation_scan','propagation_xy_maps','position_reconstruction') else None,
                     leading_threshold_only=analysis=='position_reconstruction')
        self.writer=PlotWriter(directory,reader.run,conditions['plot'],geometry.get('rows',[]),context)
        self.minimum=conditions['min_valid'];self.bins=conditions['plot']['bins']
        self.stage_edges=[spatial_edges(self.positions[:,a]) for a in range(3)]
        self.known_axes=[] if pixels is None else [a for a in (0,1) if np.isfinite(pixels[np.isfinite(pixels).any(axis=1),a]).all()]
        self.event_data={};self.densities={};self.histograms={};self.expected={k:np.zeros(4,dtype=int) for k in ('height','charge')}
        self.distribution_usage={k:dict(invalid=np.zeros(4,dtype=int),rejected=np.zeros(4,dtype=int)) for k in ('height','charge')}
        self.channel=channel;self.diagnostic_axis=None;self.center=None;self.width=None;self.boundaries=None;self.regions=[]
        self.distance_values={k:{} for k in ('height','charge')};self.interval_histograms={}
        self.time_edges=bounds([s[k] for r in records for s in r['time'] for k in ('minimum','maximum')],self.bins)
        self.voltage_edges=bounds([v for r in records for v in r['mean']],self.bins)
        self.xy_edges=[bounds(list(self.positions[:,a])+([] if pixels is None else list(pixels[:,a]))+
            [s['coordinates'][a][k] for r in records for pops in r['reco'].values() for s in pops.values()
             for k in ('minimum','maximum')],self.bins) for a in (0,1)]
        if analysis=='propagation_xy_maps':
            self.densities={key:np.zeros((6,len(edges)-1,len(self.time_edges)-1),dtype=np.int64) for key,edges in
                            [('x',self.stage_edges[0]),('y',self.stage_edges[1]),('voltage',self.voltage_edges)]}
        if analysis=='position_reconstruction' and pixels is not None:
            for method in conditions['reconstruction']:
                for pop in POPS:
                    for n in (2,3,4):
                        self.event_data[method['name'],pop,n]=np.zeros((self.bins,self.bins),np.int64) if self.xy else []
        if analysis in ('threshold_histograms','electrode_voltage_overlay'):
            options=conditions['plot']
            for key in ('height','charge'):
                if analysis=='electrode_voltage_overlay' and key=='charge':continue
                stem='voltage' if key=='height' else 'charge'
                for zoom in (False,True):
                    width=options.get(stem+('_zoom' if zoom else '')+'_bin_width',(.5 if key=='height' else 1) if zoom else (1 if key=='height' else 5))
                    limits=options.get(stem+'_zoom',(-5,50) if key=='height' else (0,100)) if zoom else None
                    edges=histogram_edges(records,key,width,limits)
                    self.histograms[key,zoom]=(edges,np.zeros((4,len(edges)-1),np.int64),np.zeros(4,np.int64),np.zeros(4,np.int64))
            self._diagnostics(geometry,axis)

    def _diagnostics(self,geometry,axis):
        rows=geometry.get('rows',[])
        if self.xy or self.axis==2:
            self.writer.suppressed.append('Distance/interval plots require a 1D X/Y scan');return
        self.diagnostic_axis=self.axis if axis is None else 'xy'.index(axis.lower())
        if self.diagnostic_axis!=self.axis:raise ValueError('Diagnostic axis must match the 1D scan axis')
        bands=[r for r in rows if str(r.get('axis','')).lower()=='xy'[self.diagnostic_axis]]
        if not bands:
            self.writer.suppressed.append('Distance/interval plots: axis electrode bands are not configured');self.diagnostic_axis=None;return
        centers=sorted(set(float(r['center_um']) for r in bands))
        if not np.isfinite(centers).all():raise ValueError('Invalid electrode centers')
        electrode=next((r for r in bands if int(r.get('channel',0))==self.channel),None)
        if self.analysis=='threshold_histograms':
            if electrode is None:
                self.writer.suppressed.append(f'Distance plots: electrode C{self.channel} not configured');self.diagnostic_axis=None;return
            self.center=float(electrode['center_um']);self.width=float(electrode['width_um']) if electrode.get('width_um') else None
        else:
            self.boundaries=np.array(centers)
            names=['Scan start']+[str(next(r.get('label',f'{v:g}') for r in bands if float(r['center_um'])==v)) for v in centers]+['Scan end']
            for i in range(len(centers)+1):
                self.regions.append(dict(label=f'{names[i]} to {names[i+1]}',finite=0,samples=0,requested=0,invalid=0,rejected=0,
                                         lower_um=centers[i-1] if i else None,upper_um=centers[i] if i<len(centers) else None))
            for zoom in (False,True):
                edges=self.histograms['height',zoom][0]
                self.interval_histograms[zoom]=(edges,np.zeros((len(self.regions),len(edges)-1),np.int64),
                                                np.zeros(len(self.regions),np.int64),np.zeros(len(self.regions),np.int64))

    @staticmethod
    def _add_hist(target,values,index):
        edges,counts,under,over=target
        c,_=np.histogram(values,edges);low=int((values<edges[0]).sum());high=int((values>edges[-1]).sum())
        if c.sum()+low+high!=len(values):raise ValueError('Histogram coverage mismatch')
        counts[index]+=c;under[index]+=low;over[index]+=high

    def accumulate(self,sample_ids=None,event_ids=None):
        needs=self.analysis in ('propagation_xy_maps','position_reconstruction','threshold_histograms','electrode_voltage_overlay')
        if not needs or (self.analysis=='position_reconstruction' and self.pixels is None):return
        for data in self.reader.batches(sample_ids,event_ids):
            result=calculate(data,self.conditions,self.pixels if self.analysis=='position_reconstruction' else None)
            record=self.by_id[data['sample_id']]
            if self.densities:
                for ch in range(4):
                    if record['time'][ch]['n']<self.minimum:continue
                    mask=result['time_valid'][:,ch];y=data['cfd50_time_ns'][mask,ch]
                    for key,hist in self.densities.items():
                        edges=self.voltage_edges if key=='voltage' else self.stage_edges['xy'.index(key)]
                        x=record['mean'][ch] if key=='voltage' else data['position']['xy'.index(key)]
                        counts,_,_=np.histogram2d(np.full(len(y),x),y,bins=(edges,self.time_edges))
                        if counts.sum()!=len(y):raise ValueError('CFD density under/overflow')
                        hist[ch]+=counts.astype(np.int64);hist[5]+=counts.astype(np.int64)
                        if ch==record['leading']:hist[4]+=counts.astype(np.int64)
            if self.analysis=='position_reconstruction' and self.pixels is not None:
                for r in result['reco']:
                    for pop,mask in [('method_valid',r['valid']),('common',r['common'])]:
                        if int(mask.sum())<self.minimum:continue
                        key=r['condition'],pop,r['n']
                        if self.xy and len(self.known_axes)==2:
                            points=r['reco'][mask];h,_,_=np.histogram2d(points[:,0],points[:,1],bins=self.xy_edges)
                            if h.sum()!=int(mask.sum()):raise ValueError('Reconstruction XY under/overflow')
                            self.event_data[key]+=h.astype(np.int64)
                        elif not self.xy and self.axis in self.known_axes:
                            self.event_data[key].append(np.column_stack((np.full(int(mask.sum()),data['position'][self.axis]),r['reco'][mask,self.axis])))
            if self.histograms:
                for key,field in [('height','peak_height_mv'),('charge','charge_8mv_mv_ns')]:
                    if (key,False) not in self.histograms:continue
                    for ch in range(4):
                        mask=(result['quality_reasons'][:,ch]=='ok') & np.isfinite(data[field][:,ch])
                        if key=='charge':mask &= np.isin(data['charge_status'][:,ch],[0,2])
                        computable=np.isfinite(data[field][:,ch]) & ((data['feature_status'][:,ch]==0) if key=='height' else np.isin(data['charge_status'][:,ch],[0,2]))
                        invalid=int((~computable).sum());rejected=int((computable & ~mask).sum())
                        self.distribution_usage[key]['invalid'][ch]+=invalid
                        self.distribution_usage[key]['rejected'][ch]+=rejected
                        values=data[field][mask,ch];self.expected[key][ch]+=len(values)
                        for zoom in (False,True):self._add_hist(self.histograms[key,zoom],values,ch)
                        if ch!=self.channel-1 or self.diagnostic_axis is None:continue
                        coordinate=float(data['position'][self.diagnostic_axis])
                        if self.analysis=='threshold_histograms':self.distance_values[key].setdefault(coordinate-self.center,[]).append(values.copy())
                        elif key=='height':
                            region=int(np.searchsorted(self.boundaries,coordinate,side='right'))
                            self.regions[region]['finite']+=len(values);self.regions[region]['samples']+=1
                            self.regions[region]['requested']+=len(data['event_ids'])
                            self.regions[region]['invalid']+=invalid;self.regions[region]['rejected']+=rejected
                            for zoom in (False,True):self._add_hist(self.interval_histograms[zoom],values,region)

    def draw(self):
        w=self.writer
        if self.analysis in ('scan_amplitude','scan_xy_maps'):draw_voltage(w,self.records,self.axis,self.xy)
        elif self.analysis=='propagation_scan':draw_scan(w,self.records,self.axis,self.minimum)
        elif self.analysis=='propagation_xy_maps':draw_xy(w,self.records,self.minimum,self.densities,self.stage_edges,self.voltage_edges,self.time_edges)
        elif self.analysis=='position_reconstruction':
            if self.pixels is not None:draw_position(w,self.records,self.conditions['reconstruction'],self.known_axes,self.axis,self.xy,self.minimum,self.event_data,self.xy_edges)
            else:w.suppressed.append('Position reconstruction omitted: electrode configuration unavailable')
        elif self.analysis=='threshold_histograms':
            draw_histograms(w,self.histograms,self.expected,self.distribution_usage)
            if self.diagnostic_axis is not None:draw_distances(w,self.distance_values,self.center,self.width,self.channel,self.diagnostic_axis)
        elif self.analysis=='electrode_voltage_overlay':
            if self.diagnostic_axis is not None:draw_intervals(w,self.interval_histograms,self.regions,self.channel)
        return w.descriptions,w.entries,w.suppressed

    def usage_summary(self):
        if not self.histograms:return {}
        result=dict(distribution_usage={k:dict(used=self.expected[k],**self.distribution_usage[k])
                    for k in self.expected if (k,False) in self.histograms})
        if self.regions:result['regions']=self.regions
        return result
