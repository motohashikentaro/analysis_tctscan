"""Voltage/charge scans and spatial summaries."""
import numpy as np
from feature_analysis import voltage_series
from feature_plot_support import COLORS,common_limits

LABELS=['C1','C2','C3','C4','Leading','Leading + subleading','Top3','Total']
SERIES_COLORS=COLORS+['#56B4E9','#E69F00','#999999','#222222']


def draw_voltage(writer,records,axis,xy):
    positions=np.array([r['position'] for r in records]);means=np.array([r['mean'] for r in records])
    charge=np.array([r['charge_mean'] for r in records])
    voltage=voltage_series(means);qseries=voltage_series(means,charge)
    for key,series,unit in [('amplitude',voltage,'Voltage [mV]'),('charge',qseries,'Charge [mV ns]')]:
        if not xy:
            fig,axes=writer.figure(size=(12,8));ax=axes[0]
            order=np.argsort(positions[:,axis],kind='stable')
            for i,label in enumerate(LABELS):writer.curve(ax,positions[order,axis],series[order,i],label,SERIES_COLORS[i],line=False,marker=['o','s','^','v','D','P','X','*'][i])
            ax.legend(ncol=2,fontsize=9)
            writer.setup(ax,f'Stage {"XYZ"[axis]} [um]',unit,ylim=(0,max(1,np.nanmax(series)*1.4) if np.isfinite(series).any() else 1),stage_axis=axis)
            writer.save(fig,axes,f'{key}_vs_{"xyz"[axis]}.png','Mean event '+unit,'Finite values before quality cuts','sample_statistic',
                        'Eight series; sums of independent channel means; charge uses voltage ranking. No error bars.',usage_key='voltage' if key=='amplitude' else 'charge')
        else:
            # Leading, subleading, top two, top three, total.
            orders=[r['order'] for r in records]
            sub=np.array([values[order[1]] if np.isfinite(a[order[1]]) else np.nan for values,a,order in zip(means if key=='amplitude' else charge,means,orders)])
            values=[series[:,4],sub,series[:,5],series[:,6],series[:,7]]
            limits1=common_limits(values[:2],minimum=0);limits2=common_limits(values[2:],minimum=0)
            fig,axes=writer.figure(2,3)
            for i,(ax,v,title) in enumerate(zip(axes,values,['Leading','Subleading','Leading + subleading','Top3','Total'])):
                writer.map(ax,positions,v,unit,limits1 if i<2 else limits2);ax.set_title(title)
            axes[-1].axis('off');axes[-1].text(.05,.8,'Finite event means\nBefore quality cuts\nRanked by mean Voltage',va='top')
            writer.save(fig,axes,f'{key if key=="charge" else "amplitude"}_maps_xy.png',unit+' XY maps','Finite values before quality cuts','sample_map',usage_key='voltage' if key=='amplitude' else 'charge')
    if xy:
        fig,axes=writer.figure(1,2)
        for rank,(ax,title) in enumerate(zip(axes,['Leading channel','Subleading channel'])):
            vals=[int(r['order'][rank])+1 if np.isfinite(r['mean'][r['order'][rank]]) else None for r in records]
            writer.map(ax,positions,vals,'Channel',discrete=True);ax.set_title(title)
        writer.save(fig,axes,'channel_maps_xy.png','Voltage-ranked channels','Mean voltage ranking','sample_map',usage_key='voltage')
