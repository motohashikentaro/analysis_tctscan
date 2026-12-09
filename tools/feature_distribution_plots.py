"""Event histograms, distance quantiles, and electrode-interval overlays."""
import numpy as np
from matplotlib.colors import LogNorm
from feature_plot_support import COLORS,spatial_edges,interval_text


def histogram_edges(records,key,width,zoom=None):
    low=min([0.]+[r['ranges'][key]['minimum'] for r in records if r['ranges'][key]['n']])
    high=max([width]+[r['ranges'][key]['maximum'] for r in records if r['ranges'][key]['n']])
    low,high=(np.floor(low/width)*width,(np.floor(high/width)+1)*width) if zoom is None else zoom
    count=int(np.ceil((high-low)/width))
    if not 1<=count<=2000000:raise ValueError('Histogram range/bin width produces an invalid number of bins')
    return low+np.arange(count+1)*width


def draw_histograms(writer,histograms,expected,usage=None):
    for (key,zoom),(edges,counts,under,over) in histograms.items():
        unit='Voltage [mV]' if key=='height' else 'Charge [mV ns]'
        fig,axes=writer.figure(2,4,size=(17,8))
        for row,scale in enumerate(('linear','log')):
            for ch in range(4):
                ax=axes[row*4+ch];writer.histogram(ax,counts[ch],edges,f'C{ch+1}',COLORS[ch])
                if scale=='log':ax.set_ylim(.7,max(2,int(counts[ch].max())*1.3))
                else:ax.set_ylim(bottom=0)
                ax.set_yscale(scale)
                detail='' if usage is None else f"\nInvalid={usage[key]['invalid'][ch]}, excluded={usage[key]['rejected'][ch]}"
                writer.setup(ax,unit,'Events / bin',f'C{ch+1} | N={expected[key][ch]}'+detail)
                writer.text(ax,.97,.96,f'Under={under[ch]}\nOver={over[ch]}',ha='right',va='top',fontsize=8)
                if key=='height':writer.reference_line(ax,'x',8,color='black',ls='--',lw=.8)
        filename=('voltage' if key=='height' else 'charge')+'_histogram'+('_zoom' if zoom else '')+'.png'
        writer.save(fig,axes,filename,unit+(' zoom' if zoom else ' full range'),'Named selection per channel; computable values','event_histogram',
                    'No normalization; Q=0 included. 8 mV line is a reference only. Counts outside the displayed range are annotated.')


def draw_distances(writer,values,center,width,channel,axis):
    for absolute in (False,True):
        fig,axes=writer.figure(2,2,size=(13,9))
        for row,key in enumerate(('height','charge')):
            grouped={}
            for distance,batches in values[key].items():
                grouped.setdefault(abs(distance) if absolute else distance,[]).extend(batches)
            coordinates=sorted(grouped)
            arrays=[np.concatenate(grouped[d]) for d in coordinates]
            arrays=[v[np.isfinite(v)] for v in arrays]
            all_values=np.concatenate(arrays) if arrays else np.array([])
            step=1 if key=='height' else 5
            low=min(0,float(all_values.min())) if len(all_values) else 0
            high=max(step,float(all_values.max())) if len(all_values) else step
            ye=np.arange(np.floor(low/step)*step,(np.floor(high/step)+2)*step,step)
            xe=spatial_edges(coordinates or [0])
            counts=np.array([np.histogram(v,ye)[0] for v in arrays],dtype=int) if arrays else np.zeros((1,len(ye)-1),int)
            left,right=axes[row*2:row*2+2];unit='Voltage [mV]' if key=='height' else 'Charge [mV ns]'
            image=left.pcolormesh(xe,ye,np.ma.masked_equal(counts.T,0),norm=LogNorm(vmin=1,vmax=max(2,int(counts.max()))),cmap='viridis')
            fig.colorbar(image,ax=left,label='Events (log color)')
            # The whole density panel is one series for optional standalone output.
            def replay(target,c=counts,x=xe,y=ye):
                im=target.pcolormesh(x,y,np.ma.masked_equal(c.T,0),norm=LogNorm(vmin=1,vmax=max(2,int(c.max()))),cmap='viridis')
                target.figure.colorbar(im,ax=target,label='Events (log color)')
            writer._register(left,'Events',int(counts.sum()),replay,'events')
            means=[v.mean() if len(v) else np.nan for v in arrays]
            median=[np.median(v) if len(v) else np.nan for v in arrays]
            q16=[np.quantile(v,.16) if len(v) else np.nan for v in arrays];q84=[np.quantile(v,.84) if len(v) else np.nan for v in arrays]
            writer.percentile_band(right,coordinates,q16,q84,color=COLORS[0],alpha=.2,label='16–84% of events')
            writer.curve(right,coordinates,means,'Mean',COLORS[1]);writer.curve(right,coordinates,median,'Median',COLORS[0]);right.legend(loc="upper right",fontsize=8)
            xlabel=('Absolute' if absolute else 'Signed')+f' distance from C{channel} [{"XY"[axis]}, um]'
            for ax in (left,right):
                writer.setup(ax,xlabel,unit)
                if key=='charge' and writer.options.get('y_range') is None:ax.set_ylim(bottom=0)
                writer.reference_line(ax,'x',0,color='grey',ls='--',lw=.8)
                if width is not None:writer.span(ax,0 if absolute else -width/2,width/2,color='grey',alpha=.18)
            left.set_title('Event counts');right.set_title('Statistics at each distance')
        name=f'C{channel}_distance_'+('absolute' if absolute else 'signed')+'.png'
        writer.save(fig,axes,name,f'C{channel} electrode distance; center={center:g} um','Computable selected values; no minimum count',
                    'event_histogram_and_statistics','Absolute distance pools both sides. Percentile band describes event spread, not mean uncertainty.')


def draw_intervals(writer,histograms,regions,channel):
    for zoom,(edges,counts,under,over) in histograms.items():
        fig,axes=writer.figure(2,2,size=(14,10))
        for normalized in (False,True):
            for column,scale in enumerate(('linear','log')):
                ax=axes[int(normalized)*2+column]
                for i,region in enumerate(regions):
                    label=f"{region['label']} {interval_text(region.get('lower_um'),region.get('upper_um'))} um\nS={region.get('samples',0)} | N={region['finite']} | invalid={region.get('invalid',0)} | excluded={region.get('rejected',0)}"
                    writer.histogram(ax,counts[i],edges,label,f'C{i%10}',region['finite'] if normalized else None)
                if scale=='log':ax.set_ylim(bottom=1e-8,top=max(1.,ax.get_ylim()[1]))
                else:ax.set_ylim(bottom=0)
                ax.set_yscale(scale)
                writer.setup(ax,f'C{channel} Voltage [mV]','Probability density [1/mV]' if normalized else 'Events / bin')
                writer.reference_line(ax,'x',8,color='black',ls='--',lw=.8);ax.legend(loc="upper right",fontsize=6.5)
        name=f'C{channel}_voltage_overlay'+('_zoom' if zoom else '')+'.png'
        writer.save(fig,axes,name,'Electrode-center intervals','All selected finite voltage; electrode areas included','event_histogram',
                    'Density uses all finite entries in each region, including outside zoom. Boundaries belong to the higher-coordinate interval.')
