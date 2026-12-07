"""Run-local geometry and XY output helpers; no template timing dependency."""
from array import array
import csv
import json
from pathlib import Path

import numpy as np

COLORS = ('#0072B2', '#D55E00', '#009E73', '#CC79A7')
LABELS = {'A': 'Voltage', 'A2': 'Voltage squared', 'Q': 'Charge'}
METHODS = [(n, w) for n in (2, 3, 4) for w in ('A', 'A2', 'Q')]


def read_csv(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream))


def detect_readouts(points, candidates, geometry, channels=(1, 2, 3, 4),
                    pad=100., pitch=500., min_ratio=2., min_separation=1.25, min_response=None):
    """Accept only locally dominant, uniquely preferred observed electrode candidates.

    Extra candidates remain unassigned (not asserted to be GND). A missing/ambiguous
    requested channel leaves all reconstruction disabled, rather than inventing a pad.
    """
    axes = geometry['varying_axes']
    if axes != ['x', 'y']:
        raise ValueError('Automatic readout assignment requires an XY scan')
    if pad != 100. or pitch != 500.:
        raise ValueError('Automatic geometry requires 100 um square pads on 500 um pitch')
    if min_response is None:
        from analysis_quality import load_quality
        min_response = load_quality()['min_amplitude_mv']
    scores = np.zeros((len(candidates), 4))
    xy = np.array([[p['x_um'], p['y_um']] for p in points])
    amps = np.array([[p[f'amplitude_c{ch}_mv'] for ch in range(1, 5)] for p in points])
    for i, candidate in enumerate(candidates):
        distance = np.max(np.abs(xy - [candidate['x_um'], candidate['y_um']]), axis=1)
        ring = (distance > pad/2) & (distance <= pitch*.3)
        if ring.any():
            scores[i] = np.nanmedian(amps[ring], axis=0)
        scores[i] = np.nan_to_num(scores[i], nan=0., posinf=0., neginf=0.).clip(min=0.)
        candidate.update(electrode_role='unassigned', readout_channel=0,
                         electrode_label=f"E{candidate['candidate_id']} (unassigned)")
    diagnostics, assignments = [], {}
    lattice_ok = bool(candidates) and all(
        geometry.get('lattice_phase_intervals', {}).get(a, {}).get('consistent', False) for a in axes)
    for ch in channels:
        order = np.argsort(-scores[:, ch-1], kind='stable')
        if not len(order):
            diagnostics.append(dict(channel=ch, accepted=False, reason='no_observed_candidates'))
            continue
        i = int(order[0]); score = scores[i, ch-1]
        competitor = max(np.delete(scores[i], ch-1))
        runner_up = scores[order[1], ch-1] if len(order) > 1 else 0.
        # Ratios are compared by multiplication, avoiding undefined 0/0 and infinity in JSON.
        accepted = bool(lattice_ok and score >= min_response and score >= min_ratio*competitor
                        and score >= min_separation*runner_up)
        diagnostics.append(dict(channel=ch, candidate_id=candidates[i]['candidate_id'],
                                score_mv=float(score), competing_channel_mv=float(competitor),
                                next_candidate_mv=float(runner_up), accepted=accepted,
                                reason='accepted' if accepted else 'ambiguous_response_or_lattice'))
        if accepted:
            assignments[ch] = i
    if len(set(assignments.values())) != len(assignments):
        raise ValueError('Internal error: automatic readout assignment is not one-to-one')
    for ch, i in assignments.items():
        candidates[i].update(electrode_role='readout', readout_channel=ch, electrode_label=f'C{ch}')
    complete = len(assignments) == len(channels)
    pixels = np.full((4, 2), np.nan)
    if complete:
        for ch, i in assignments.items():
            pixels[ch-1] = [candidates[i]['x_um'], candidates[i]['y_um']]
    geometry['automatic_assignment'] = dict(
        complete=complete, channels=list(channels), pad_size_um=pad, pitch_um=pitch,
        local_channel_ratio=min_ratio, candidate_separation_ratio=min_separation,
        minimum_surrounding_response_mv=min_response,
        scores_mv=scores.tolist(), decisions=diagnostics,
        policy='Observed candidates only; non-readout status is unassigned, not inferred ground; ambiguity disables reconstruction')
    return pixels if complete else None


def electrode_color(candidate):
    ch = int(candidate.get('readout_channel', 0))
    return COLORS[ch-1] if ch else '#777777'


def draw_regions(ax, candidates, axis=None):
    from matplotlib.patches import Rectangle
    seen = set()
    for c in candidates:
        color = electrode_color(c)
        if axis:
            center = c[f'{axis}_um']
            key = (center, color)
            if key in seen:
                continue
            seen.add(key)
            # A translucent rectangle remains visible over density histograms.
            ax.axvspan(center-50, center+50, color=color, alpha=.16, zorder=3)
        else:
            ax.add_patch(Rectangle((c['x_um']-50, c['y_um']-50), 100, 100,
                                   facecolor='none', edgecolor=color, linewidth=1.4, zorder=4))
            ax.annotate(c.get('electrode_label', f"E{c['candidate_id']}"),
                        (c['x_um'], c['y_um']), xytext=(3, 3), textcoords='offset points',
                        fontsize=7, color=color, zorder=5)


def edges(centers):
    centers = np.unique(centers).astype(float)
    if len(centers) < 2:
        return np.array([centers[0]-.5, centers[0]+.5])
    return np.r_[centers[0]-(centers[1]-centers[0])/2,
                 (centers[:-1]+centers[1:])/2, centers[-1]+(centers[-1]-centers[-2])/2]


def value_edges(values, bins=160):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    low, high = (float(values.min()), float(values.max())) if len(values) else (0., 1.)
    margin = max((high-low)*.02, 1e-6)
    return np.linspace(low-margin, high+margin, bins+1)


def root_hist(name, counts, xe, ye, xlabel, ylabel, entries=None):
    import ROOT
    h = ROOT.TH2D(name, f';{xlabel};{ylabel};Events', len(xe)-1, array('d', xe),
                  len(ye)-1, array('d', ye))
    h.SetDirectory(0)
    for ix, iy in np.argwhere(counts != 0):
        h.SetBinContent(int(ix)+1, int(iy)+1, float(counts[ix, iy]))
    h.SetEntries(float(np.sum(counts) if entries is None else entries))
    return h


def fill_density(hist, xs, ys):
    """TH2.FillN: one unweighted entry for every selected event, with ROOT statistics."""
    x = np.ascontiguousarray(xs, dtype='d'); y = np.ascontiguousarray(ys, dtype='d')
    if len(x):
        hist.FillN(len(x), x, y, np.ones(len(x), dtype='d'))


def histogram_counts(hist):
    return np.array([[hist.GetBinContent(i+1, j+1) for j in range(hist.GetNbinsY())]
                     for i in range(hist.GetNbinsX())])


def finite_graph(xs, ys):
    """Use the empty constructor also when no eligible position remains."""
    import ROOT
    graph = ROOT.TGraph()
    for x, y in zip(xs, ys):
        if np.isfinite(x) and np.isfinite(y):
            graph.SetPoint(graph.GetN(), float(x), float(y))
    return graph


def draw_density(ax, counts, xe, ye, xlabel, ylabel, candidates, axis=None, vmax=None):
    mesh = ax.pcolormesh(xe, ye, np.ma.masked_equal(counts.T, 0), cmap='viridis',
                         shading='flat', vmin=0, vmax=vmax)
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    if axis:
        draw_regions(ax, candidates, axis)
    return mesh


def project_statistics(summaries):
    """Equal mean of eligible position-wise statistics, never pooled-event stddev."""
    result = []
    for population in ('method_valid', 'common_9'):
        for axis in 'xy':
            coords = sorted({float(r[f'{axis}_um']) for r in summaries})
            for n, weight in METHODS:
                rows = [r for r in summaries if r['population'] == population
                        and int(r['n_pixels']) == n and r['weight'] == weight]
                for coordinate in coords:
                    selected = [r for r in rows if float(r[f'{axis}_um']) == coordinate and int(r['map_valid'])]
                    row = dict(population=population, axis=axis, coordinate_um=coordinate,
                               n_pixels=n, weight=weight, n_positions=len(selected))
                    for metric in ('stddev', 'bias', 'rms', 'valid_fraction'):
                        key = 'valid_fraction' if metric == 'valid_fraction' else f'{axis}_{metric}_um'
                        vals = [float(r[key]) for r in selected if r[key] != '' and np.isfinite(float(r[key]))]
                        row[metric] = float(np.mean(vals)) if vals else np.nan
                    row['reconstructed'] = coordinate + row['bias']
                    result.append(row)
    return result


def position_outputs(points, candidates, summaries, reconstruction, output):
    """ROOT event densities, 9-condition maps and X/Y projected comparison graphs."""
    import ROOT
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import check_position as check
    ROOT.gROOT.SetBatch(True)
    output = Path(output)
    root = ROOT.TFile(str(output/'xy_histograms.root'), 'CREATE')
    if root.IsZombie():
        raise OSError('Cannot create XY histograms')
    spatial = {axis: edges([p[f'{axis}_um'] for p in points]) for axis in 'xy'}
    stage = {int(p['event_number']): p for p in points}
    eligible = {(r['population'], int(r['event_number']), int(r['n_pixels']), r['weight'])
                for r in summaries if int(r['map_valid'])}
    # Centroid coordinates lie inside the readout bounding box. Use the union with
    # stage coordinates; all finite reconstructed values fit without quantile cuts.
    pixel_rows = read_csv(output/'pixels_used.csv')
    reco_edges = {a: value_edges([p[f'{a}_um'] for p in points] +
                                [r[f'{a}_um'] for r in pixel_rows if r[f'{a}_um'] != '']) for a in 'xy'}
    histograms = {}
    for population in ('method_valid', 'common_9'):
        for axis in 'xy':
            for n, weight in METHODS:
                name = f'{population}_{axis}_reconstruction_n{n}_{weight}'
                histograms[population, axis, n, weight] = root_hist(
                    name, np.zeros((len(spatial[axis])-1, len(reco_edges[axis])-1)),
                    spatial[axis], reco_edges[axis], f'Stage {axis.upper()} [um]', f'Reconstructed {axis.upper()} [um]')
    # Bound memory to one measurement point; retain event-level Fill statistics.
    with Path(reconstruction).open() as stream:
        import itertools
        for event, group in itertools.groupby(csv.DictReader(stream), lambda r: int(r['event_number'])):
            values = {key: ([], []) for key in histograms}
            for r in group:
                n, w = int(r['n_pixels']), r['weight']
                for pop, flag in (('method_valid', 'valid'), ('common_9', 'common_valid')):
                    if r[flag] != '1' or r['valid'] != '1' or (pop, event, n, w) not in eligible:
                        continue
                    for a in 'xy':
                        if r[f'{a}_dut_um'] and np.isfinite(float(r[f'{a}_dut_um'])):
                            xs, ys = values[pop, a, n, w]
                            xs.append(stage[event][f'{a}_um']); ys.append(float(r[f'{a}_dut_um']))
            for key, (xs, ys) in values.items():
                fill_density(histograms[key], xs, ys)
    manifest = []
    for pop in ('method_valid', 'common_9'):
        for a in 'xy':
            arrays = [histogram_counts(histograms[pop, a, n, w]) for n, w in METHODS]
            vmax = max(1., max(float(h.max()) for h in arrays))
            fig, axs = plt.subplots(3, 3, figsize=(14, 11), constrained_layout=True)
            for ax, (n, w), counts in zip(axs.flat, METHODS, arrays):
                h = histograms[pop, a, n, w]
                mesh = draw_density(ax, counts, spatial[a], reco_edges[a], f'Stage {a.upper()} [um]',
                                    f'Reconstructed {a.upper()} [um]', candidates, a, vmax)
                low, high = spatial[a][0], spatial[a][-1]
                ax.plot([low, high], [low, high], '--', color='red', linewidth=.7)
                ax.set_title(f'{n} ch / {LABELS[w]} / N={int(h.GetEntries())}')
                attach_regions(h, candidates, a)
                root.cd(); h.Write()
                manifest.append(dict(name=h.GetName(), n_events=int(h.GetEntries()), axis=a,
                                     population=pop, n_pixels=n, weight=w))
            fig.colorbar(mesh, ax=list(axs.flat), label='Events')
            fig.suptitle(f'{pop}: event reconstruction density; other stage axis pooled')
            fig.savefig(output/f'{pop}_{a}_reconstruction_hist2d.png', dpi=130); plt.close(fig)
    # Preserve the 9-condition maps numerically in ROOT, including explicit masks.
    for pop in ('method_valid', 'common_9'):
        for n, w in METHODS:
            rows = [r for r in summaries if r['population'] == pop and int(r['n_pixels']) == n and r['weight'] == w]
            for metric in ('x_bias_um', 'y_bias_um', 'x_stddev_um', 'y_stddev_um', 'x_rms_um', 'y_rms_um',
                           'valid_fraction', 'n_valid', 'map_valid'):
                grid = np.zeros((len(spatial['x'])-1, len(spatial['y'])-1))
                for r in rows:
                    v = float(r[metric]) if r[metric] != '' else np.nan
                    valid = metric in ('valid_fraction', 'n_valid', 'map_valid') or int(r['map_valid'])
                    if valid and np.isfinite(v):
                        ix = np.searchsorted(spatial['x'], float(r['x_um']), side='right')-1
                        iy = np.searchsorted(spatial['y'], float(r['y_um']), side='right')-1
                        grid[ix, iy] = v
                h = root_hist(f'{pop}_{metric}_n{n}_{w}', grid, spatial['x'], spatial['y'], 'Stage X [um]', 'Stage Y [um]', 0)
                h.GetZaxis().SetTitle(metric); attach_regions(h, candidates); root.cd(); h.Write()
    projections = project_statistics(summaries)
    check.write_csv(output/'xy_projections.csv', projections)
    for pop in ('method_valid', 'common_9'):
        for a in 'xy':
            for metric in ('stddev', 'bias', 'rms', 'valid_fraction', 'reconstructed'):
                for layout in ('weights', 'channels'):
                    fig, axs = plt.subplots(1, 3, figsize=(17, 5), sharex=True, sharey=True, constrained_layout=True)
                    for i, ax in enumerate(axs):
                        methods = [(i+2, w) for w in ('A', 'A2', 'Q')] if layout == 'weights' else [(n, ('A', 'A2', 'Q')[i]) for n in (2, 3, 4)]
                        for j, (n, w) in enumerate(methods):
                            rows = [r for r in projections if r['population'] == pop and r['axis'] == a and r['n_pixels'] == n and r['weight'] == w]
                            xs = np.array([r['coordinate_um'] for r in rows]); ys = np.array([r[metric] for r in rows])
                            ax.plot(xs, ys, '.-', color=COLORS[j], label=LABELS[w] if layout == 'weights' else f'{n} ch')
                            mask = np.isfinite(ys)
                            graph = finite_graph(xs[mask], ys[mask])
                            graph.SetName(f'{pop}_{a}_{metric}_n{n}_{w}_{layout}')
                            graph.SetTitle(f';Stage {a.upper()} [um];Mean position-wise {metric}')
                            root.cd(); graph.Write()
                        draw_regions(ax, candidates, a)
                        ax.set_xlabel(f'Stage {a.upper()} [um]'); ax.legend(); ax.grid(alpha=.2)
                        ax.set_title(f'{i+2} ch' if layout == 'weights' else LABELS[('A', 'A2', 'Q')[i]])
                        if metric == 'stddev': ax.set_ylim(0, 100)
                        elif metric == 'valid_fraction': ax.set_ylim(0, 1)
                        elif metric == 'rms': ax.set_ylim(bottom=0)
                        else: ax.axhline(0, color='gray', linestyle=':')
                    axs[0].set_ylabel('Mean position-wise '+metric+(' [um]' if metric != 'valid_fraction' else ''))
                    fig.suptitle(f'{pop}: {a.upper()} projection; equal weight per eligible XY position')
                    fig.savefig(output/f'{pop}_{a}_{metric}_projection_overlay_{layout}.png', dpi=130); plt.close(fig)
    definition = dict(densities=manifest, projections='Arithmetic mean of eligible position-wise statistics at fixed X or Y; equal position weights; no pooled-event stddev',
                      density_selection='Valid events at positions passing min_valid, separately for method_valid/common_9; no thinning',
                      electrode_regions='100 um squares at detected centers; projected bands on stage axes; center sampling bounds recorded separately',
                      candidates=candidates)
    ROOT.TNamed('definitions', json.dumps(definition)).Write()
    root.Close()
    (output/'xy_outputs.json').write_text(json.dumps(definition, indent=2)+'\n')


def attach_regions(hist, candidates, axis=None):
    """Persist the same overlays in ROOT objects, in addition to PNG rendering."""
    import ROOT
    seen = set()
    for c in candidates:
        color = ROOT.TColor.GetColor(electrode_color(c))
        if axis:
            center = c[f'{axis}_um']
            if (center, color) in seen:
                continue
            seen.add((center, color))
            box = ROOT.TBox(center-50, hist.GetYaxis().GetXmin(), center+50, hist.GetYaxis().GetXmax())
            box.SetFillColorAlpha(color, .16)
        else:
            box = ROOT.TBox(c['x_um']-50, c['y_um']-50, c['x_um']+50, c['y_um']+50)
            box.SetFillStyle(0)
        box.SetLineColor(color)
        hist.GetListOfFunctions().Add(box)
        ROOT.SetOwnership(box, False)


def propagation_outputs(directory, candidates):
    """Independent channel XY maps, event densities and equal-position projections."""
    import ROOT
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import check_position as check
    ROOT.gROOT.SetBatch(True)
    directory = Path(directory)
    conditions = json.loads((directory/'conditions.json').read_text())
    rows = read_csv(directory/'channel_position_values.csv')
    leading = read_csv(directory/'position_values.csv')
    spatial = {a: edges([float(r[f'{a}_um']) for r in leading]) for a in 'xy'}
    indexed = {(int(r['event_number']), int(r['channel'])): r for r in rows}
    leaders = {int(r['event_number']): int(r['leading_channel']) for r in leading}
    eligible = {key for key, r in indexed.items() if r['graph_valid'] == '1'}
    voltage_edges = value_edges([float(r['amplitude_mV']) for r in rows])
    # CFD crossings lie after baseline end and no later than signal end. Padding
    # keeps boundary values in regular bins without an arbitrary event quantile cut.
    delay_edges = value_edges([conditions['baseline_window_ns'][1], conditions['signal_window_ns'][1]], 240)
    all_edges = dict(x=spatial['x'], y=spatial['y'], voltage=voltage_edges)
    labels = dict(x='Stage X [um]', y='Stage Y [um]', voltage='Channel mean-waveform Voltage [mV]')
    histograms = {}
    root = ROOT.TFile(str(directory/'xy_histograms.root'), 'CREATE')
    if root.IsZombie():
        raise OSError('Cannot create CFD histograms')
    for selection in ('leading', 'all_channels', 'C1', 'C2', 'C3', 'C4'):
        for a, xe in all_edges.items():
            histograms[selection, a] = root_hist(f'delay_vs_{a}_{selection}', np.zeros((len(xe)-1, len(delay_edges)-1)),
                                                xe, delay_edges, labels[a], 'CFD delay [ns]')
    import itertools
    with (directory/'all_channels_delay.csv').open() as stream:
        for event, group in itertools.groupby(csv.DictReader(stream), lambda r: int(r['event_number'])):
            buffers = {key: ([], []) for key in histograms}
            for r in group:
                ch = int(r['channel'])
                if r['valid'] != '1' or (event, ch) not in eligible:
                    continue
                summary = indexed[event, ch]
                selections = ['all_channels', f'C{ch}']
                if ch == leaders[event]: selections.append('leading')
                for selection in selections:
                    for a in all_edges:
                        xs, ys = buffers[selection, a]
                        xs.append(float(summary['amplitude_mV']) if a == 'voltage' else float(r[f'{a}_um']))
                        ys.append(float(r['delay_ns']))
            for key, (xs, ys) in buffers.items():
                fill_density(histograms[key], xs, ys)
    manifest = []
    for selection in ('leading', 'all_channels', 'C1', 'C2', 'C3', 'C4'):
        for a, xe in all_edges.items():
            h = histograms[selection, a]
            fig, ax = plt.subplots(figsize=(8, 6), constrained_layout=True)
            mesh = draw_density(ax, histogram_counts(h), xe, delay_edges, labels[a], 'CFD delay [ns]',
                                candidates, a if a in 'xy' else None)
            if a in 'xy': attach_regions(h, candidates, a)
            ax.set_title(f'{selection}: event CFD delays; N={int(h.GetEntries())}')
            fig.colorbar(mesh, ax=ax, label='Events')
            fig.savefig(directory/(h.GetName()+'.png'), dpi=130); plt.close(fig)
            root.cd(); h.Write()
            manifest.append(dict(name=h.GetName(), n_events=int(h.GetEntries()), selection=selection, axis=a,
                                 regular_bin_events=int(h.Integral()), total_events=int(h.Integral(0, h.GetNbinsX()+1, 0, h.GetNbinsY()+1))))
    # Every channel gets its own map and mask; invalid time values are explicit
    # zero placeholders in ROOT and gray in PNG, matching the leading maps.
    channel_root = ROOT.TFile(str(directory/'channel_maps.root'), 'CREATE')
    if channel_root.IsZombie():
        raise OSError('Cannot create channel maps')
    for ch in range(1, 5):
        channel_rows = [r for r in rows if int(r['channel']) == ch]
        for metric in ('mean_delay_ns', 'median_delay_ns', 'stddev_ns', 'stderr_ns', 'valid_fraction', 'n_valid', 'graph_valid'):
            grid = np.zeros((len(spatial['x'])-1, len(spatial['y'])-1))
            display = np.full_like(grid, np.nan)
            for r in channel_rows:
                valid = metric in ('valid_fraction', 'n_valid', 'graph_valid') or r['graph_valid'] == '1'
                v = float(r[metric]) if r[metric] else np.nan
                ix = np.searchsorted(spatial['x'], float(r['x_um']), side='right')-1
                iy = np.searchsorted(spatial['y'], float(r['y_um']), side='right')-1
                if valid and np.isfinite(v):
                    grid[ix, iy] = display[ix, iy] = v
            name = f'{metric}_xy_C{ch}'
            h = root_hist(name, grid, spatial['x'], spatial['y'], 'Stage X [um]', 'Stage Y [um]', 0)
            h.GetZaxis().SetTitle(metric); attach_regions(h, candidates)
            channel_root.cd(); h.Write()
            fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
            cmap = plt.get_cmap('viridis').copy(); cmap.set_bad('#d9d9d9')
            mesh = ax.pcolormesh(spatial['x'], spatial['y'], np.ma.masked_invalid(display.T), cmap=cmap,
                                 vmin=0 if metric in ('valid_fraction', 'graph_valid') else None,
                                 vmax=1 if metric in ('valid_fraction', 'graph_valid') else None)
            ax.set_xlabel('Stage X [um]'); ax.set_ylabel('Stage Y [um]'); ax.set_aspect('equal')
            draw_regions(ax, candidates)
            fig.colorbar(mesh, ax=ax, label=metric); ax.set_title(f'C{ch}: {metric}')
            fig.savefig(directory/(name+'.png'), dpi=130); plt.close(fig)
    ROOT.TNamed('electrode_detection', json.dumps(candidates)).Write()
    channel_root.Close()
    projections = []
    for a in 'xy':
        for metric in ('mean_delay_ns', 'stddev_ns', 'stderr_ns'):
            fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
            for ch in range(1, 5):
                channel_rows = [r for r in rows if int(r['channel']) == ch]
                xs, ys = [], []
                for coordinate in sorted({float(r[f'{a}_um']) for r in channel_rows}):
                    selected = [r for r in channel_rows if float(r[f'{a}_um']) == coordinate
                                and r['graph_valid'] == '1' and r[metric]]
                    value = float(np.mean([float(r[metric]) for r in selected])) if selected else np.nan
                    xs.append(coordinate); ys.append(value)
                    projections.append(dict(axis=a, coordinate_um=coordinate, channel=ch, metric=metric,
                                            value=value, n_positions=len(selected)))
                ax.plot(xs, ys, '.-', color=COLORS[ch-1], label=f'C{ch}')
                finite = np.isfinite(ys)
                graph = finite_graph(np.asarray(xs)[finite], np.asarray(ys)[finite])
                graph.SetName(f'{metric}_{a}_projection_C{ch}')
                graph.SetTitle(f';Stage {a.upper()} [um];Mean position-wise {metric}')
                root.cd(); graph.Write()
            draw_regions(ax, candidates, a)
            ax.set_xlabel(f'Stage {a.upper()} [um]'); ax.set_ylabel('Mean position-wise '+metric)
            ax.set_title('Equal weight per eligible XY position'); ax.legend(); ax.grid(alpha=.2)
            fig.savefig(directory/f'{metric}_{a}_projection.png', dpi=130); plt.close(fig)
    check.write_csv(directory/'xy_projections.csv', projections)
    definition = dict(densities=manifest, voltage='Per-position per-channel trigger-aligned mean-waveform amplitude; all selected events before quality cuts',
                      selection='Independent CFD validity and per-channel min_valid; leading fixed from maximum mean-waveform amplitude at each position',
                      projections='Equal mean of eligible position-wise statistics; not pooled-event stddev',
                      electrode_regions=candidates)
    root.cd(); ROOT.TNamed('definitions', json.dumps(definition)).Write(); root.Close()
    (directory/'xy_outputs.json').write_text(json.dumps(definition, indent=2)+'\n')
    # Annotate existing leading-channel maps without changing the stored numerical
    # objects. This happens inside a fresh run directory before outer finalization.
    annotate_root_maps(directory/'maps.root', directory, candidates)


def annotate_root_maps(source, directory, candidates):
    """PNG views of existing ROOT XY objects with run-local electrode regions."""
    import ROOT
    import matplotlib.pyplot as plt
    f = ROOT.TFile(str(source), 'READ')
    if f.IsZombie():
        raise OSError(f'Cannot read {source}')
    mask = f.Get('valid_mask_xy')
    for key in f.GetListOfKeys():
        h = key.ReadObj()
        if not h.InheritsFrom('TH2'): continue
        xe = np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1, h.GetNbinsX()+2)])
        ye = np.array([h.GetYaxis().GetBinLowEdge(i) for i in range(1, h.GetNbinsY()+2)])
        values = histogram_counts(h).T
        if mask and h.GetName() in ('propagation_delay_xy', 'median_delay_xy', 'delay_stddev_xy', 'delay_stderr_xy'):
            values = np.where(histogram_counts(mask).T > 0, values, np.nan)
        fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
        cmap = plt.get_cmap('viridis').copy(); cmap.set_bad('#d9d9d9')
        mesh = ax.pcolormesh(xe, ye, np.ma.masked_invalid(values), cmap=cmap)
        draw_regions(ax, candidates)
        ax.set_xlabel('Stage X [um]'); ax.set_ylabel('Stage Y [um]'); ax.set_aspect('equal')
        ax.set_title(h.GetName()); fig.colorbar(mesh, ax=ax, label=h.GetZaxis().GetTitle())
        fig.savefig(Path(directory)/(h.GetName()+'.png'), dpi=130); plt.close(fig)
    f.Close()
