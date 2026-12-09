"""Position reconstruction figures; populations are local to each named condition."""
import numpy as np
from feature_plot_support import numeric,common_limits,METHOD_COLORS

POPS=('method_valid','common')


def get_value(record,method,pop,axis,metric,minimum):
    s=record['reco'][method][pop]
    if metric=='valid_fraction':return s['n_valid']/record['requested']
    if s['n_valid']<minimum:return np.nan
    if metric=='reconstructed':return s['coordinates'][axis]['mean']
    return s['residual'][axis]['mean' if metric=='bias' else metric]


def limits_for(metric,values,xy=False):
    if metric=='valid_fraction':return (0,1)
    if metric=='stddev' and not xy:return (0,100)
    return common_limits(values,minimum=0 if metric in ('stddev','rms') else None)


def draw_position(writer,records,methods,known_axes,stage_axis,xy,minimum,event_data,xy_edges):
    positions=np.array([r['position'] for r in records])
    labels={m['name']:m.get('label',m['name']) for m in methods}
    for method in methods:
        c=method['name']
        for pop in POPS:
            for axis,metric in [(a,m) for a in known_axes for m in ('bias','stddev','rms')]+[(None,'valid_fraction')]:
                arrays=[numeric([get_value(r,f'{c}_n{n}',pop,axis,metric,minimum) for r in records]) for n in (2,3,4)]
                limits=limits_for(metric,arrays,xy)
                fig,axes=writer.figure(1,3)
                for n,ax,values in zip((2,3,4),axes,arrays):
                    if xy:writer.map(ax,positions,values,metric+(' [um]' if axis is not None else ''),limits)
                    else:
                        order=np.argsort(positions[:,stage_axis],kind='stable')
                        writer.curve(ax,positions[order,stage_axis],values[order],f'{n} ch',METHOD_COLORS[n-2])
                        writer.setup(ax,f'Stage {"XYZ"[stage_axis]} [um]',metric+(' [um]' if axis is not None else ''),ylim=limits,stage_axis=stage_axis)
                        if metric=='bias':writer.reference_line(ax,'y',0,color='grey',ls=':')
                    ax.set_title(f'{labels[c]} | {n} ch'+(f' | {"XY"[axis]}' if axis is not None else ''))
                    accepted=sum(r['reco'][f'{c}_n{n}'][pop]['n_valid'] for r in records)
                    writer.text(ax,.02,.98,f'Valid={accepted}/{sum(r["requested"] for r in records)}',va='top',fontsize=8)
                name=f'{c}_{pop}_'+(f'{"xy"[axis]}_' if axis is not None else '')+metric+'.png'
                writer.save(fig,axes,name,f'{labels[c]} {pop} {metric}',f'{pop}: within {c}; min_valid per sample except fraction',
                            'sample_map' if xy else 'sample_statistic','Residual=reconstructed-stage; sample stddev uses N-1; RMS includes bias.')
            if (xy and len(known_axes)==2) or (not xy and stage_axis in known_axes):
                fig,axes=writer.figure(1,3)
                maximum=max(1,max(int(event_data[c,pop,n].max()) for n in (2,3,4))) if xy else None
                # Coordinate ranges are common across the three methods.
                if not xy:
                    vectors=[positions[:,stage_axis]]
                    for n in (2,3,4):
                        vectors += [a[:,1] for a in event_data[c,pop,n]]
                    low,high=common_limits(vectors);margin=max((high-low)*.02,1.)
                    limits=(low-margin,high+margin)
                for n,ax in zip((2,3,4),axes):
                    if xy:
                        h=event_data[c,pop,n];writer.density(ax,h,*xy_edges,'Reconstructed X [um]','Reconstructed Y [um]',(0,maximum))
                        ax.set_aspect('equal',adjustable='box');writer.bands(ax)
                    else:
                        chunks=event_data[c,pop,n]
                        points=np.concatenate(chunks) if chunks else np.empty((0,2))
                        writer.scatter(ax,points[:,0],points[:,1],f'{n} ch',METHOD_COLORS[n-2])
                        writer.identity_line(ax,limits,color='black',ls='--',lw=.8)
                        writer.setup(ax,f'Stage {"XY"[stage_axis]} [um]',f'Reconstructed {"XY"[stage_axis]} [um]',ylim=limits,stage_axis=stage_axis,equal=True)
                        if writer.options.get('x_range') is None:ax.set_xlim(*limits)
                    plotted=sum(s[1] for s in getattr(ax,'_tct_series',[]))
                    successful=sum(r['reco'][f'{c}_n{n}'][pop]['n_valid'] for r in records)
                    total=sum(r['requested'] for r in records)
                    ax.set_title(f'{labels[c]} | {n} ch')
                    writer.text(ax,.03,.97,f'Successful={successful}/{total}\nPlotted={plotted}',va='top',fontsize=8)
                suffix='reconstruction_xy' if xy else f'{"xy"[stage_axis]}_reconstruction'
                writer.save(fig,axes,f'{c}_{pop}_{suffix}.png',f'{labels[c]} reconstructed coordinates',f'{pop} within {c}; eligible samples',
                            'reconstructed_xy' if xy else 'event_scatter','One event per point/fill; no thinning, jitter, or event-coordinate output.')
            else:writer.suppressed.append(f'{c}/{pop}: reconstruction distribution omitted: required coordinate axes unavailable')
    if xy:
        for pop in POPS:
            for axis in known_axes:
                for metric in ('stddev','bias','rms','valid_fraction','reconstructed'):
                    curves={};contributions={}
                    for method in methods:
                        c=method['name']
                        for n in (2,3,4):
                            groups={}
                            for r in records:
                                s=r['reco'][f'{c}_n{n}'][pop]
                                if metric!='valid_fraction' and s['n_valid']<minimum:continue
                                value=get_value(r,f'{c}_n{n}',pop,axis,metric,minimum)
                                if value is not None and np.isfinite(value):groups.setdefault(r['position'][axis],[]).append(value)
                            xs=sorted(groups);curves[c,n]=(xs,[float(np.mean(groups[x])) for x in xs])
                            contributions[c,n]=[len(groups[x]) for x in xs]
                    limits=limits_for(metric,[numeric(y) for _,y in curves.values()])
                    for method in methods:
                        c=method['name'];fig,axes=writer.figure(size=(9,5));ax=axes[0]
                        for n in (2,3,4):writer.curve(ax,*curves[c,n],f'{n} ch',METHOD_COLORS[n-2],sample_counts=contributions[c,n])
                        _projection_axes(writer,ax,axis,metric,limits)
                        writer.save(fig,axes,f'{c}_{pop}_{"xy"[axis]}_{metric}_projection.png',f'{labels[c]} {metric} projection',
                                    f'{pop} within {c}; equal eligible-sample weights','sample_statistic','Mean position-wise statistics, not pooled events.')
                    if len(methods)>1:
                        fig,axes=writer.figure(1,3)
                        for n,ax in zip((2,3,4),axes):
                            for i,m in enumerate(methods):writer.curve(ax,*curves[m['name'],n],labels[m['name']],METHOD_COLORS[i%3],
                                marker=['o','s','^','v','D','P','X'][i%7],sample_counts=contributions[m['name'],n])
                            _projection_axes(writer,ax,axis,metric,limits);ax.set_title(f'{n} ch')
                        writer.save(fig,axes,f'compare_conditions_{pop}_{"xy"[axis]}_{metric}_projection.png',f'Condition {metric} projection',
                                    f'{pop} computed separately within each condition','sample_statistic','Condition populations may differ; counts are recorded separately.')
    elif stage_axis in known_axes:
        for metric in ('stddev','bias','reconstruction'):
            curves={}
            for method in methods:
                c=method['name']
                for n in (2,3,4):
                    if metric=='reconstruction':
                        pieces=event_data[c,'common',n];p=np.concatenate(pieces) if pieces else np.empty((0,2));curves[c,n]=(p[:,0],p[:,1])
                    else:
                        ordered=sorted(records,key=lambda r:r['position'][stage_axis]);curves[c,n]=([r['position'][stage_axis] for r in ordered],
                            [get_value(r,f'{c}_n{n}','common',stage_axis,metric,minimum) for r in ordered])
            limits=limits_for(metric,[numeric(y) for _,y in curves.values()])
            if metric=='reconstruction':
                lo,hi=common_limits([numeric(v) for pair in curves.values() for v in pair])
                margin=max((hi-lo)*.02,1.);limits=(lo-margin,hi+margin)
            for method in methods:
                c=method['name'];fig,axes=writer.figure(size=(9,5));ax=axes[0]
                for n in (2,3,4):_comparison_series(writer,ax,curves[c,n],f'{n} ch',METHOD_COLORS[n-2],metric)
                _projection_axes(writer,ax,stage_axis,metric,limits)
                writer.save(fig,axes,f'{c}_common_{"xy"[stage_axis]}_{metric}_overlay.png',f'{labels[c]} common compare channels',
                            f'2/3/4ch common within {c}','event_scatter' if metric=='reconstruction' else 'sample_statistic')
            if len(methods)>1:
                fig,axes=writer.figure(1,3)
                for n,ax in zip((2,3,4),axes):
                    for i,m in enumerate(methods):_comparison_series(writer,ax,curves[m['name'],n],labels[m['name']],METHOD_COLORS[i%3],metric)
                    _projection_axes(writer,ax,stage_axis,metric,limits);ax.set_title(f'{n} ch')
                writer.save(fig,axes,f'compare_conditions_{"xy"[stage_axis]}_{metric}.png','Compare reconstruction conditions',
                            'Common within each condition, not across all conditions','event_scatter' if metric=='reconstruction' else 'sample_statistic')


def _comparison_series(writer,ax,points,label,color,metric):
    if metric=='reconstruction':writer.scatter(ax,*points,label,color)
    else:writer.curve(ax,*points,label,color)


def _projection_axes(writer,ax,axis,metric,limits):
    label=f'Reconstructed {"XY"[axis]} [um]' if metric=='reconstruction' else metric+(' [um]' if metric!='valid_fraction' else '')
    writer.setup(ax,f'Stage {"XYZ"[axis]} [um]',label,ylim=limits,stage_axis=axis,equal=metric=='reconstruction')
    if metric=='bias':writer.reference_line(ax,'y',0,color='grey',ls=':')
    if metric=='reconstruction':
        if writer.options.get('x_range') is None:ax.set_xlim(*limits)
        writer.identity_line(ax,limits,color='black',ls='--',lw=.8)
    ax.legend(loc="upper right",fontsize=8)
