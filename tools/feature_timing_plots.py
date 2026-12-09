"""CFD means, independent-channel spatial maps, projections and event densities."""
import numpy as np
from feature_plot_support import COLORS,numeric,common_limits


def draw_scan(writer,records,axis,minimum):
    for voltage in (False,True):
        fig,axes=writer.figure(1,2,size=(13,5))
        values=[s['mean']+sign*(s['stderr'] or 0.) for r in records for s in r['time'] if s['n']>=minimum for sign in (-1,1)]
        lo,hi=common_limits([numeric(values)]);pad=max((hi-lo)*.15,.005)
        for all_channels,ax in enumerate(axes):
            for ch in range(4):
                rows=[r for r in records if (all_channels or r['leading']==ch) and r['time'][ch]['n']>=minimum]
                x=[r['mean'][ch] if voltage else r['position'][axis] for r in rows]
                y=[r['time'][ch]['mean'] for r in rows];error=[r['time'][ch]['stderr'] for r in rows]
                writer.curve(ax,x,y,f'C{ch+1}',COLORS[ch],error,line=False,marker=['o','s','^','v'][ch])
            xlabel='Mean event Voltage [mV]' if voltage else f'Stage {"XYZ"[axis]} [um]'
            writer.setup(ax,xlabel,'Mean CFD50 [ns]','All channels' if all_channels else 'Leading',
                         ylim=(lo-pad,hi+2*pad),stage_axis=None if voltage else axis)
            ax.legend(loc="upper right",fontsize=8)
        name='propagation_delay_vs_'+('voltage' if voltage else 'stage_position')+'.png'
        writer.save(fig,axes,name,'Mean CFD50 ± standard error','Independent channel selection; fixed leading; per-sample min_valid',
                    'sample_statistic','Vertical errors are standard errors, no horizontal errors; voltage axis precedes quality cuts.')


def draw_xy(writer,records,minimum,densities,stage_edges,voltage_edges,time_edges):
    positions=np.array([r['position'] for r in records])
    for metric,filename,label in [('mean','propagation_mean_xy.png','Mean CFD50 [ns]'),
                                  ('fraction','propagation_valid_fraction_xy.png','Valid fraction')]:
        values=[]
        for panel in range(5):
            row=[]
            for r in records:
                ch=panel if panel<4 else r['leading'];s=r['time'][ch] if ch is not None else None
                row.append(None if s is None else s['n']/r['requested'] if metric=='fraction' else s['mean'] if s['n']>=minimum else None)
            values.append(numeric(row))
        limits=(0,1) if metric=='fraction' else common_limits(values)
        fig,axes=writer.figure(2,3)
        for panel,(ax,value) in enumerate(zip(axes,values)):
            writer.map(ax,positions,value,label,limits);ax.set_title(f'C{panel+1}' if panel<4 else 'Leading')
        axes[-1].axis('off')
        writer.save(fig,axes,filename,label+' XY','CFD selection; fraction displayed below min_valid','sample_map')
    fig,axes=writer.figure(1,2,size=(13,5))
    for axis,ax in enumerate(axes):
        for ch in range(4):
            grouped={}
            for r in records:
                s=r['time'][ch]
                if s['n']>=minimum:grouped.setdefault(r['position'][axis],[]).append(s['mean'])
            x=sorted(grouped);y=[np.mean(grouped[v]) for v in x]
            writer.curve(ax,x,y,f'C{ch+1}',COLORS[ch],sample_counts=[len(grouped[v]) for v in x])
        writer.setup(ax,f'Stage {"XY"[axis]} [um]','Mean position-wise CFD50 [ns]',stage_axis=axis);ax.legend(loc="upper right",fontsize=8)
    writer.save(fig,axes,'propagation_mean_projection.png','CFD mean X/Y projections','Equal weight per eligible sample','sample_statistic',
                'Arithmetic mean of position-wise means, not pooled events; no error bars.')
    titles=['C1','C2','C3','C4','Leading','All channels']
    for key,hists in densities.items():
        xe=voltage_edges if key=='voltage' else stage_edges['xy'.index(key)]
        xlabel='Mean event Voltage [mV]' if key=='voltage' else f'Stage {key.upper()} [um]'
        limits=(0,max(1,max(int(h.max()) for h in hists)))
        fig,axes=writer.figure(2,3)
        for ax,h,title in zip(axes,hists,titles):
            writer.density(ax,h,xe,time_edges,xlabel,'CFD50 [ns]',limits);ax.set_title(title)
            if key!='voltage':writer.bands(ax,'xy'.index(key))
        writer.save(fig,axes,f'propagation_vs_{key}.png','Event CFD50 vs '+key,
                    'Valid events at samples passing min_valid; independent channels','event_histogram',
                    'Counts are not normalized. All channels counts event-channel observations, up to four per event.')
