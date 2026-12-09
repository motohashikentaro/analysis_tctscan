"""Shared scientific plotting; only PNG and compact descriptions are persisted."""
from pathlib import Path
import re
import textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

COLORS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7']
METHOD_COLORS = COLORS[:3]


def spatial_edges(values):
    values = np.unique(values)
    return np.r_[values[0]-(values[1]-values[0])/2, (values[1:]+values[:-1])/2,
                 values[-1]+(values[-1]-values[-2])/2] if len(values)>1 else np.array([values[0]-.5,values[0]+.5])


def bounds(values, bins):
    values = np.asarray([v for v in values if v is not None and np.isfinite(v)])
    lo,hi = (float(values.min()),float(values.max())) if len(values) else (0.,1.)
    pad = max((hi-lo)*.02, abs(lo)*1e-9, 1e-6)
    if lo==hi: pad=max(abs(lo)*.01,.5)
    return np.linspace(lo-pad,hi+pad,bins+1)


def numeric(values):
    return np.array([np.nan if v is None else v for v in values],dtype=float)


def kind_and_axis(positions):
    varied=[a for a in range(3) if np.ptp(positions[:,a])>1e-6]
    return ('xy',0) if 0 in varied and 1 in varied else ('1d',varied[0] if varied else 0)


def common_limits(values, minimum=None, maximum=None):
    finite=np.concatenate([np.asarray(v).ravel() for v in values]) if len(values) else np.array([])
    finite=finite[np.isfinite(finite)]
    lo,hi=(float(finite.min()),float(finite.max())) if len(finite) else (0.,1.)
    if minimum is not None: lo=minimum
    if maximum is not None: hi=maximum
    if lo==hi: hi=lo+max(abs(lo)*.01,1.)
    return lo,hi


def interval_text(lower,upper):
    return f"{'(' if lower is None else '['}{'-inf' if lower is None else format(lower,'g')}, {'inf' if upper is None else format(upper,'g')})"


class PlotWriter:
    def __init__(self,directory,run,options,rows=(),context=None):
        self.directory=Path(directory);self.run=run;self.options=options;self.rows=rows or []
        self.descriptions={};self.entries={};self.suppressed=[]
        self.context=context or {}

    def decorate(self,ax,description,draw):
        """Draw shared context once and replay it for every standalone series."""
        draw(ax)
        if not hasattr(ax,'_tct_decorations'):ax._tct_decorations=[]
        ax._tct_decorations.append((description,draw))

    def reference_line(self,ax,axis,value,**style):
        self.decorate(ax,dict(kind='reference_line',axis=axis,value=value),
                      lambda target:getattr(target,'axvline' if axis=='x' else 'axhline')(value,**style))

    def identity_line(self,ax,limits,**style):
        self.decorate(ax,dict(kind='identity_line'),lambda target:target.plot(limits,limits,**style))

    def span(self,ax,lower,upper,**style):
        self.decorate(ax,dict(kind='electrode_span',lower=lower,upper=upper),
                      lambda target:target.axvspan(lower,upper,**style))

    def percentile_band(self,ax,x,lower,upper,**style):
        self.decorate(ax,dict(kind='percentile_band',percentiles=[16,84]),
                      lambda target:target.fill_between(x,lower,upper,**style))

    def text(self,ax,x,y,value,**style):
        self.decorate(ax,dict(kind='annotation',text=value),
                      lambda target:target.text(x,y,value,transform=target.transAxes,**style))

    def figure(self,rows=1,columns=1,size=None):
        fig,axes=plt.subplots(rows,columns,figsize=size or (5*columns,4*rows),squeeze=False,constrained_layout=True)
        return fig,list(axes.flat)

    def bands(self,ax,axis=None):
        for row in self.rows:
            width=row.get('width_um')
            if width is None or not np.isfinite(float(width)) or float(width)<=0: continue
            channel=int(row.get('channel',0));color=COLORS[channel-1] if 1<=channel<=4 else '#777777'
            width=float(width)
            if axis is not None:
                center=row.get('center_um') if row.get('axis','').lower()=='xyz'[axis] else row.get('xyz'[axis]+'_um')
                if center in (None,''):continue
                ax.axvspan(float(center)-width/2,float(center)+width/2,color=color,alpha=.16,zorder=-2,
                           label='Electrode '+str(row.get('label',f'C{channel}')))
            elif all(row.get(a+'_um') not in (None,'') for a in ('x','y')):
                ax.add_patch(Rectangle((float(row['x_um'])-width/2,float(row['y_um'])-width/2),width,width,
                                      fill=False,edgecolor=color,alpha=.6,linewidth=.8))

    def setup(self,ax,xlabel,ylabel,title='',ylim=None,stage_axis=None,equal=False):
        ax.set(xlabel=xlabel,ylabel=ylabel,title=title)
        ax._tct_stage_axis=stage_axis
        if ylim is not None:ax.set_ylim(*ylim)
        if self.options.get('x_range') is not None:ax.set_xlim(*self.options['x_range'])
        if self.options.get('y_range') is not None:ax.set_ylim(*self.options['y_range'])
        if equal:ax.set_aspect('equal',adjustable='box')
        if stage_axis is not None:self.bands(ax,stage_axis)
        ax.grid(alpha=.15)

    def curve(self,ax,x,y,label,color=None,yerr=None,line=True,marker='o',size=3,sample_counts=None):
        x,y=np.asarray(x),numeric(y)
        mask=np.isfinite(x)&np.isfinite(y)
        error=None if yerr is None else np.nan_to_num(numeric(yerr)[mask],nan=0.)
        x,y=x[mask],y[mask]
        def draw(target):
            return target.errorbar(x,y,yerr=error,label=label,color=color,marker=marker,markersize=size,
                                   linestyle='-' if line else 'none',linewidth=1)
        draw._tct_color=color
        draw._tct_error="standard error" if error is not None else "none"
        if sample_counts is not None:
            samples=np.asarray(sample_counts)[mask]
            draw._tct_samples=dict(total=int(samples.sum()),minimum=int(samples.min()) if len(samples) else 0,
                                   maximum=int(samples.max()) if len(samples) else 0)
        draw(ax)
        self._register(ax,label,len(y),draw)

    def scatter(self,ax,x,y,label,color=None):
        x,y=np.asarray(x),np.asarray(y);mask=np.isfinite(x)&np.isfinite(y);x,y=x[mask],y[mask]
        def draw(target):return target.scatter(x,y,s=1,alpha=.12,linewidths=0,color=color,label=label,rasterized=True)
        draw._tct_color=color
        draw(ax);self._register(ax,label,len(y),draw,'events')

    def histogram(self,ax,counts,edges,label,color=None,denominator=None):
        values=counts if denominator is None else counts/denominator/np.diff(edges) if denominator else np.zeros_like(counts,dtype=float)
        def draw(target):return target.stairs(values,edges,label=label,color=color,linewidth=1.2)
        draw._tct_color=color
        draw(ax);self._register(ax,label,int(counts.sum()),draw,'events')

    def _register(self,ax,label,count,draw,unit='points'):
        draw._tct_unit=unit
        if not hasattr(ax,'_tct_series'):ax._tct_series=[]
        ax._tct_series.append((label,int(count),draw))

    def map(self,ax,positions,values,label,limits=None,discrete=False):
        positions=np.asarray(positions);values=numeric(values)
        xs,ys=np.unique(positions[:,0]),np.unique(positions[:,1])
        grid=np.full((len(ys),len(xs)),np.nan)
        seen=set()
        for pos,value in zip(positions,values):
            key=(pos[0],pos[1])
            if key in seen:raise ValueError('Repeated XY coordinates: select a single Z layer/sample set')
            seen.add(key);grid[np.searchsorted(ys,pos[1]),np.searchsorted(xs,pos[0])]=value
        cmap=plt.get_cmap('viridis').copy();cmap.set_bad('#d9d9d9')
        from matplotlib.colors import ListedColormap,BoundaryNorm
        limits=self.options.get('color_range',limits)
        kwargs=dict(cmap=cmap,vmin=limits[0] if limits else None,vmax=limits[1] if limits else None)
        if discrete:kwargs=dict(cmap=ListedColormap(COLORS),norm=BoundaryNorm(np.arange(.5,5),4))
        def draw(target):
            image=target.pcolormesh(spatial_edges(xs),spatial_edges(ys),np.ma.masked_invalid(grid),shading='flat',**kwargs)
            bar=target.figure.colorbar(image,ax=target,label=label)
            if discrete:bar.set_ticks([1,2,3,4],labels=['C1','C2','C3','C4'])
            target._tct_clim=list(image.get_clim())
            return image
        draw(ax);self._register(ax,label,int(np.isfinite(values).sum()),draw,'samples')
        self.setup(ax,'Stage X [um]','Stage Y [um]',equal=True);self.bands(ax)

    def density(self,ax,counts,xe,ye,xlabel,ylabel,limits=None):
        limits=self.options.get('color_range',limits)
        def draw(target):
            image=target.pcolormesh(xe,ye,np.ma.masked_equal(counts.T,0),shading='flat',cmap='viridis',
                                   vmin=limits[0] if limits else 0,vmax=limits[1] if limits else max(1,int(counts.max())))
            target.figure.colorbar(image,ax=target,label='Events')
            target._tct_clim=list(image.get_clim());return image
        draw(ax);self._register(ax,'Events',int(counts.sum()),draw,'events')
        self.setup(ax,xlabel,ylabel)

    def save(self,fig,axes,name,purpose,population,operation,notes='',individual=True,usage_key=None):
        fig.suptitle(self.run+' | '+purpose,fontsize=12)
        annotation=self.caption(population,usage_key)
        if annotation:
            width=max(70,int(fig.get_size_inches()[0]*14))
            fig.supxlabel('\n'.join(textwrap.fill(line,width) for line in annotation),fontsize=7)
        fig._tct_annotation=annotation
        self._write(fig,axes,name,purpose,population,operation,notes)
        if individual and self.options.get('individual_plots'):
            for index,source in enumerate(axes):
                series=getattr(source,'_tct_series',[])
                for j,(label,count,replay) in enumerate(series):
                    one,targets=self.figure(size=(8,6));target=targets[0];replay(target)
                    self.setup(target,source.get_xlabel(),source.get_ylabel(),source.get_title(),ylim=source.get_ylim(),stage_axis=getattr(source,'_tct_stage_axis',None))
                    target.set_xlim(source.get_xlim());target.set_xscale(source.get_xscale());target.set_yscale(source.get_yscale())
                    target.set_aspect(source.get_aspect(),adjustable=source.get_adjustable())
                    target._tct_series=[(label,count,replay)]
                    if operation in ('sample_map','reconstructed_xy'):
                        target.set_aspect('equal',adjustable='box');self.bands(target)
                    for description,draw in getattr(source,'_tct_decorations',[]):
                        self.decorate(target,description,draw)
                    target.legend(loc="upper right",fontsize=8) if target.get_legend_handles_labels()[0] else None
                    suffix=re.sub(r'[^a-zA-Z0-9_-]+','_',label).strip('_') or str(j+1)
                    self.save(one,targets,f'{Path(name).stem}__panel{index+1}_{suffix}.png',purpose+' | '+label,
                              population,operation,notes,individual=False,usage_key=usage_key)
        plt.close(fig)

    def caption(self,population,usage_key):
        if not self.options.get('annotations',False) or not self.context:return []
        c=self.context;e=c['extraction'];selection=c['selection']
        p=selection['parameters'];selection_text=[]
        for key,value in p.items():
            if key=='min_amplitude_mv':selection_text.append(f'A>={value} mV')
            elif key=='min_snr':selection_text.append(f'S/N>={value}' if value else 'S/N cut off')
            elif key=='exclude_clipped':selection_text.append('clipped '+('excluded' if value else 'included'))
            elif key=='exclude_window_edge':selection_text.append('edge peaks '+('excluded' if value else 'included'))
            elif value is not None:selection_text.append(f'{key}={value}')
        if c.get('leading_threshold_only'):selection_text.append('amplitude/SNR cut on event leading only')
        if c.get('statistic_min_valid') is not None:selection_text.append(f"min_valid={c['statistic_min_valid']} for statistics")
        lines=[f"Samples={c['samples']} (IDs {c['sample_bounds']}); Events={c['events']} (ID range {c['event_bounds']}); Z={c['z_bounds_um']} um",
               f"Feature={e['condition_name']}; baseline={e['baseline_window_ns']} ns; signal={e['signal_window_ns']} ns; Q threshold={e['charge_threshold_mv']} mV; CFD fraction={e['cfd_fraction']}",
               f"Selection={selection['name']} ({', '.join(selection_text) or 'no performance cuts'}); population: {population}"]
        if usage_key:
            counts=c['mean_usage']['totals'][usage_key]
            lines.append(f"Mean {usage_key} used events: "+', '.join(f'C{i+1}={int(n)}' for i,n in enumerate(counts))+'; independent channel means')
        return lines

    def _write(self,fig,axes,name,purpose,population,operation,notes):
        if name in self.descriptions:raise ValueError(f'Duplicate plot filename: {name}')
        fig.savefig(self.directory/name,dpi=self.options['dpi'])
        panels=[]
        for ax in axes:
            if not ax.axison:continue
            series=getattr(ax,'_tct_series',[])
            panels.append(dict(title=ax.get_title(),x_axis=ax.get_xlabel(),y_axis=ax.get_ylabel(),
                               x_range=list(ax.get_xlim()),y_range=list(ax.get_ylim()),
                               x_scale=ax.get_xscale(),y_scale=ax.get_yscale(),color_range=getattr(ax,'_tct_clim',None),
                               aspect=ax.get_aspect(),decorations=[d for d,_ in getattr(ax,'_tct_decorations',[])],
                               error_bars='standard error' if any(getattr(draw,'_tct_error','none')=='standard error' for _,_,draw in series) else 'none',
                               series=[dict(label=label,entries=count,entries_unit=getattr(draw,'_tct_unit','points'),color=getattr(draw,'_tct_color',None),
                                            contributing_samples=getattr(draw,'_tct_samples',None)) for label,count,draw in series]))
        self.descriptions[name]=dict(file=name,purpose=purpose,operation=operation,population=population,
                                    panels=panels,notes=notes,annotation=getattr(fig,'_tct_annotation',[]))
        self.entries[name]=[[s['entries'] for s in p['series']] for p in panels]
