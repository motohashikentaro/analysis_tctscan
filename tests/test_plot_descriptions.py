"""Graph documentation: actual output coverage, history, and completion hooks."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT/'tools'))
import plot_descriptions as guides


class PlotGuides(unittest.TestCase):
    def make_result(self, conditions, plots):
        p = Path(tempfile.mkdtemp(prefix="plot_guide_'_", dir=PROJECT/'build'))
        (p/'conditions.json').write_text(json.dumps(conditions))
        (p/'COMPLETE').write_text('original completion\n')
        for name in plots:
            q = p/name; q.parent.mkdir(parents=True, exist_ok=True); q.write_bytes(b'fixture image contents')
        return p

    def test_historical_threshold_and_no_result_mutation(self):
        p = self.make_result(dict(analysis='propagation_xy_maps', min_amplitude_mv=8, min_valid=20), ['propagation_delay_xy.png'])
        before = {s.name: s.read_bytes() for s in p.iterdir()}
        doc = guides.write_plot_descriptions(p)
        self.assertEqual(doc['effective_conditions']['min_amplitude_mv'], 8)
        self.assertNotIn('saved_quality_profile', doc['effective_conditions'])
        for name, data in before.items(): self.assertEqual((p/name).read_bytes(), data)
        self.assertEqual(doc['conditions_sha256'], hashlib.sha256(before['conditions.json']).hexdigest())
        self.assertEqual(doc['plots'][0]['operation'], 'position_values')

    def test_event_fill_and_voltage_are_not_event_amplitude(self):
        p = self.make_result(dict(analysis='propagation_xy_maps'), ['delay_vs_voltage_C1.png', 'delay_vs_x_C1.png'])
        plots = {r['file']: r for r in guides.write_plot_descriptions(p)['plots']}
        voltage = plots['delay_vs_voltage_C1.png']
        self.assertEqual(voltage['operation'], 'event_histogram')
        self.assertIn('平均波形', voltage['x'])
        self.assertIn('個別イベントの波高ではない', voltage['fill'])
        self.assertIn('stage X', plots['delay_vs_x_C1.png']['x'])

    def test_bias_reconstruction_and_equal_position_projection(self):
        p = self.make_result(dict(analysis='pixel_position_check'), ['common_9_x_reconstruction_hist2d.png', 'common_9_x_bias_um.png', 'common_9_x_stddev_projection_overlay_weights.png'])
        (p/'geometry.json').write_text(json.dumps(dict(varying_axes=['x', 'y'])))
        plots = {r['file']: r for r in guides.write_plot_descriptions(p)['plots']}
        self.assertIn('TH2.Fill', plots['common_9_x_reconstruction_hist2d.png']['fill'])
        self.assertIn('mean(reconstructed', plots['common_9_x_bias_um.png']['color'])
        self.assertIn('等重み', plots['common_9_x_stddev_projection_overlay_weights.png']['aggregation'])
        self.assertIn('イベント数で重み付けしない', plots['common_9_x_stddev_projection_overlay_weights.png']['aggregation'])

    def test_parent_links_children_and_partial_excluded(self):
        p = self.make_result(dict(analysis='xy_analysis'), [])
        for name in ('child', '.hidden.partial_1'):
            c=p/name; c.mkdir(); (c/'conditions.json').write_text('{"analysis":"propagation_xy_maps"}')
            (c/'valid_mask_xy.png').touch()
        (p/'child/PLOTS.md').write_text('child guide')
        doc = guides.write_plot_descriptions(p)
        self.assertEqual(doc['plots'], [])
        self.assertEqual(doc['child_guides'], ['child/PLOTS.md'])

    def test_unknown_graph_requires_registration(self):
        p = self.make_result(dict(analysis='new_analysis'), ['new_plot.png'])
        with self.assertRaises(ValueError): guides.write_plot_descriptions(p)
        self.assertFalse((p/'PLOTS.md').exists())
        doc = guides.write_plot_descriptions(p, strict=False)
        self.assertEqual(doc['unverified_plots'], ['new_plot.png'])
        self.assertIn('推測しない', doc['plots'][0]['fill'])

    def test_saved_density_count_and_all_existing_graphs_have_definitions(self):
        p = self.make_result(dict(analysis='propagation_xy_maps'), ['delay_vs_y_C4.png'])
        (p/'xy_outputs.json').write_text(json.dumps({'densities':[dict(name='delay_vs_y_C4', n_events=123)]}))
        doc = guides.write_plot_descriptions(p)
        self.assertEqual(doc['plots'][0]['saved_plot_metadata']['xy_outputs.json']['n_events'], 123)
        base=PROJECT/'results'
        for path in base.rglob('conditions.json'):
            if any(part.startswith('.') for part in path.relative_to(base).parts): continue
            for image in guides.own_images(path.parent):
                self.assertTrue(guides.describe(image, guides.read_json(path), path.parent)['verified'], str(path.parent/image))

    def test_cpp_completion_writes_guides_with_literal_quoted_path(self):
        # Reuse the independent synthetic ROOT fixture, not any real waveform run.
        sys.path.insert(0, str(PROJECT/'tests'))
        from test_feature_root import fixture
        work=Path(tempfile.mkdtemp(prefix='plot_cpp_validation_',dir=PROJECT/'build'))
        source=work/'fixture.root'; fixture(source)
        output=work/"output 'quoted path"
        subprocess.run([str(PROJECT/'bin/average_waveforms'),str(source),'--samples','42','--events','0:1','--output-dir',str(output)], check=True, capture_output=True)
        self.assertTrue((output/'.internal/COMPLETE').is_file())
        data=json.loads((output/'.internal/plot_descriptions.json').read_text())
        self.assertEqual(len(data['plots']),len(list(output.rglob('*.png'))))
        self.assertTrue((output/'PLOT.md').is_file())



if __name__ == '__main__':
    unittest.main()
