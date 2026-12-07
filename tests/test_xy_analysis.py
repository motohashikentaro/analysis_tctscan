"""Geometry, unbiased projections and ROOT event-density tests for XY additions."""
from pathlib import Path
import sys
import unittest

import numpy as np
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'checks/position_resolution'))
import check_position as check
import xy_support as xy


class XYAnalysis(unittest.TestCase):
    def geometry(self, centers, readouts):
        rows = []
        for x in np.arange(min(c[0] for c in centers)-125, max(c[0] for c in centers)+126, 25):
            for y in np.arange(min(c[1] for c in centers)-125, max(c[1] for c in centers)+126, 25):
                dark = any(max(abs(x-cx), abs(y-cy)) <= 50 for cx, cy in centers)
                amps = [5+200*np.exp(-((x-cx)**2+(y-cy)**2)/(2*130**2)) for cx, cy in readouts]
                rows.append(dict(x_um=x, y_um=y, hit_fraction=0 if dark else 1, n_geometry=100,
                                 **{f'amplitude_c{c+1}_mv': a for c, a in enumerate(amps)}))
        candidates, geometry = check.electrode_candidates(rows, 100, 500, .1, 20)
        return rows, candidates, geometry

    def test_six_candidates_four_irregular_readouts_and_run_translation(self):
        for shift in ((0, 0), (3125, -1675)):
            centers = [(x+shift[0], y+shift[1]) for x in (1275, 1775, 2275) for y in (-875, -375)]
            readouts = [centers[i] for i in (4, 1, 2, 0)]  # deliberately not a 2x2 layout
            points, candidates, geometry = self.geometry(centers, readouts)
            self.assertEqual(len(candidates), 6)
            pixels = xy.detect_readouts(points, candidates, geometry)
            np.testing.assert_allclose(pixels, readouts)
            self.assertEqual(sum(c['electrode_role'] == 'unassigned' for c in candidates), 2)
            self.assertFalse(any(c['electrode_role'] == 'ground' for c in candidates))

    def test_one_by_four_layout(self):
        centers = [(1275+i*500, -875) for i in range(4)]
        points, candidates, geometry = self.geometry(centers, centers[::-1])
        self.assertEqual(len(candidates), 4)
        np.testing.assert_allclose(xy.detect_readouts(points, candidates, geometry), centers[::-1])

    def test_ambiguous_or_missing_geometry_disables_reconstruction(self):
        centers = [(1275+i*500, -875) for i in range(4)]
        points, candidates, geometry = self.geometry(centers, centers)
        for p in points:
            for c in range(1, 5): p[f'amplitude_c{c}_mv'] = 20.
        self.assertIsNone(xy.detect_readouts(points, candidates, geometry))
        self.assertFalse(geometry['automatic_assignment']['complete'])
        self.assertIsNone(xy.detect_readouts(points, [], geometry))

    def test_partial_readouts_do_not_use_inactive_channels(self):
        pixels = np.array([[0., 0.], [500., 0.], [np.nan, np.nan], [np.nan, np.nan]])
        batch = dict(amplitude_mv=np.array([[50., 25., 9999., np.nan]]), noise_mv=np.ones((1, 4)),
                     charge_mv_ns=np.ones((1, 4)), status=np.full((1, 4), 'ok'), charge_status=np.full((1, 4), 'ok'))
        results = check.reconstruct(batch, pixels, 15, 5)
        for r in results:
            if r['n'] == 2:
                self.assertTrue(r['valid'][0]); self.assertEqual(r['selected'][0].tolist(), [1, 2])
                self.assertTrue(np.isfinite(r['reco']).all())
            else:
                self.assertEqual(r['reason'][0], 'insufficient_readout_channels')

    def test_projection_is_equal_position_mean_and_preserves_mask(self):
        rows = []
        # Very different valid event counts must not affect the position weights.
        for y, sigma, bias, n_valid, mask in ((10., 10., -10., 20, 1), (20., 30., 40., 2000, 1), (30., 999., 999., 19, 0)):
            for pop in ('method_valid', 'common_9'):
                for n, w in check.METHODS:
                    rows.append(dict(population=pop, x_um=-500., y_um=y, n_pixels=n, weight=w,
                                     map_valid=mask, n_valid=n_valid, valid_fraction=.8,
                                     x_stddev_um=sigma, y_stddev_um=sigma, x_bias_um=bias, y_bias_um=bias,
                                     x_rms_um=sigma, y_rms_um=sigma))
        projections = xy.project_statistics(rows)
        r = next(r for r in projections if r['axis'] == 'x')
        self.assertEqual(r['n_positions'], 2)
        self.assertEqual(r['stddev'], 20.)
        self.assertEqual(r['bias'], 15.)
        self.assertEqual(r['reconstructed'], -485.)
        self.assertTrue(all(np.isnan(r['stddev']) for r in projections if r['axis'] == 'y' and r['coordinate_um'] == 30.))

    def test_root_fill_counts_statistics_and_electrode_regions(self):
        h = xy.root_hist('density_fixture', np.zeros((2, 2)), np.array([-2., 0., 2.]),
                         np.array([-4., 0., 4.]), 'Stage X', 'Reconstructed X')
        xy.fill_density(h, [-1., -1., 1.], [-2., -2., 2.])
        self.assertEqual(h.GetEntries(), 3)
        self.assertEqual(h.Integral(), 3)
        self.assertEqual(h.GetBinContent(1, 1), 2)
        self.assertAlmostEqual(h.GetMean(1), -1/3)
        xy.attach_regions(h, [dict(x_um=0., y_um=500., readout_channel=1)], 'x')
        self.assertEqual(h.GetListOfFunctions().GetSize(), 1)
        box = h.GetListOfFunctions().At(0)
        self.assertEqual((box.GetX1(), box.GetX2()), (-50., 50.))

    def test_empty_and_masked_graphs(self):
        self.assertEqual(xy.finite_graph([], []).GetN(), 0)
        self.assertEqual(xy.finite_graph([1., 2.], [np.nan, np.nan]).GetN(), 0)
        graph = xy.finite_graph([1., 2.], [np.nan, 3.])
        self.assertEqual(graph.GetN(), 1)
        self.assertEqual((graph.GetPointX(0), graph.GetPointY(0)), (2., 3.))


if __name__ == '__main__':
    unittest.main()
