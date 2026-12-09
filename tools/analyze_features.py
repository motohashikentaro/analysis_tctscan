#!/usr/bin/env python3
"""Standalone feature analyses. Each app owns the complete, documented figure set."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np
from feature_reader import FeatureReader
from feature_analysis_conditions import compose,load_geometry,DEFAULTS,PROJECT
from feature_analysis import summarize
from feature_plots import FeaturePlots
from feature_plot_support import interval_text

ANALYSES=('scan_amplitude','scan_xy_maps','propagation_scan','propagation_xy_maps',
          'position_reconstruction','threshold_histograms','electrode_voltage_overlay')


def ids(text):
    if text is None or text=='all':return None
    if not re.fullmatch(r'\d+(?::\d+)?(?:,\d+(?::\d+)?)*',text):raise ValueError('Expected IDs such as 0,10:20 or all')
    result=[]
    for part in text.split(','):
        fields=[int(v) for v in part.split(':')];lo,hi=fields[0],fields[-1]
        if hi<lo or hi-lo>1000000:raise ValueError('Invalid ID range')
        result.extend(range(lo,hi+1))
    if len(set(result))!=len(result):raise ValueError('Duplicate ID')
    return result


def native(value):
    if isinstance(value,dict):return {str(k):native(v) for k,v in value.items()}
    if isinstance(value,(list,tuple,np.ndarray)):return [native(v) for v in value]
    if isinstance(value,np.integer):return int(value)
    if isinstance(value,(float,np.floating)):return float(value) if np.isfinite(value) else None
    if isinstance(value,np.bool_):return bool(value)
    return value


def write_json(path,value):
    path.write_text(json.dumps(native(value),ensure_ascii=False,indent=2,allow_nan=False)+'\n')


def fingerprint(conditions,geometry):
    paths=[Path(__file__),Path(__file__).with_name('analysis_methods.py'),Path(__file__).with_name('feature_reader.py')]
    paths+=list(Path(__file__).parent.glob('feature_*plots.py'))
    paths += [Path(__file__).with_name(n) for n in ('feature_analysis.py','feature_analysis_conditions.py','feature_plot_support.py')]
    paths.append(Path(conditions['registry_path']))
    paths.append(DEFAULTS)
    paths += [PROJECT/'src/feature_analysis_bridge.cpp',PROJECT/'include/feature_analysis_bridge.h']
    paths += [PROJECT/'app'/(name+'.cpp') for name in ANALYSES]
    if geometry.get('source'):paths.append(Path(geometry['source']))
    return {str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(paths))}


def completed(output,signature):
    internal=output/'.internal'
    try:
        saved=json.loads((internal/'conditions.json').read_text())
        if saved.get('signature')!=signature:raise ValueError(f'Existing tag has different input, conditions or code: {output}')
        marker=json.loads((internal/'COMPLETE').read_text())
        if marker.get('signature')!=signature:return False
        catalog=json.loads((internal/'plot_descriptions.json').read_text())['plots']
        if not all((output/n).is_file() for n in ('PLOT.md','CONDITIONS.md')) or not (internal/'validation.json').is_file():return False
        for name,spec in catalog.items():
            p=output/name
            if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=spec['sha256']:return False
        return {p.name for p in output.glob('*.png')}==set(catalog)
    except json.JSONDecodeError:return False
    except ValueError:raise
    except (OSError,KeyError,TypeError):return False


def human_usage(validation,detailed=False):
    usage=validation['mean_usage'];requested=validation['events']
    lines=['','## 平均に使用したイベント数','',
           '性能カット前の計算可能な値の件数です。図の点数（サンプル数）とは別です。上位和はch独立平均の和で、共通のNとは扱いません。','',
           '| 量 | ch | 使用 | 計算不能 | 要求 |','|---|---|---:|---:|---:|']
    for key,counts in usage['totals'].items():
        for ch,n in enumerate(counts,1):lines.append(f'| {key} | C{ch} | {n} | {requested-int(n)} | {requested} |')
    if detailed:
        lines += ['','### サンプル別の使用数','','各欄の並びはC1, C2, C3, C4です。Charge=0も使用数に含めます。','',
                  '| サンプルID | 要求イベント数 | Voltage使用数 | Charge使用数 |','|---|---:|---|---|']
        for sid,counts in sorted(usage['samples'].items(),key=lambda p:int(p[0])):
            lines.append(f"| {sid} | {validation['sample_event_counts'][sid]} | {', '.join(map(str,counts['voltage']))} | {', '.join(map(str,counts['charge']))} |")
    if validation.get('distribution_usage'):
        lines += ['','## 分布の使用数','','計算不能と、選別conditionによる不採用を分けます。表示範囲外の使用値もNに含みます。','',
                  '| 量 | ch | 使用 | 計算不能 | 選別で不採用 |','|---|---|---:|---:|---:|']
        for key,counts in validation['distribution_usage'].items():
            for ch in range(4):lines.append(f"| {key} | C{ch+1} | {counts['used'][ch]} | {counts['invalid'][ch]} | {counts['rejected'][ch]} |")
    if validation.get('regions'):
        lines += ['','## 領域別の使用数','','区間の単位はµm。Nは表示範囲によらない使用イベント数で、密度規格化の分母です。','',
                  '| 領域 | 座標区間 | サンプル数 | 要求 | 使用N | 計算不能 | 選別で不採用 |','|---|---|---:|---:|---:|---:|---:|']
        for r in validation['regions']:
            lines.append(f"| {r['label']} | {interval_text(r['lower_um'],r['upper_um'])} | {r['samples']} | {r['requested']} | {r['finite']} | {r['invalid']} | {r['rejected']} |")
    return lines+['']


def human_conditions(effective,validation):
    condition=effective['conditions'];extract=effective['input']['extraction_config']
    lines=['# 使用条件','','| 項目 | 実効値 |','|---|---|',
           f"| 解析 | {effective['analysis']} |",f"| 状態 | {effective['status']} |",f"| tag | {effective['tag']} |",
           f"| feature | `{effective['input']['path']}` |",f"| 抽出condition | {extract['condition_name']} |",
           f"| 抽出方法 | {extract.get('method')} / version {extract.get('condition_version')} |",
           f"| CFD比率 | {extract.get('cfd_fraction')} |",
           f"| baseline区間ns | {extract.get('baseline_window_ns')} |",f"| 信号区間ns | {extract.get('signal_window_ns')} |",
           f"| Charge閾値mV | {extract.get('charge_threshold_mv')} |",f"| 選別condition | {condition['selection']['name']} |",
           f"| 選別関数 | {condition['selection']['function']} / version {condition['selection']['version']} |",
           f"| 最低有効数 | {condition['min_valid']}（CFD・再構成のみ） |",
           f"| 再構成condition | {', '.join(m['name'] for m in condition['reconstruction']) if effective['analysis']=='position_reconstruction' else '対象外'} |",
           f"| サンプル | {effective['selected_samples'] or '全件'} |",f"| イベント | {effective['selected_events'] or '全件'} |",
           f"| 処理数 | {validation['samples']}サンプル・{validation['events']}イベント |",
           f"| 電極設定 | {effective['geometry'].get('source') or '未設定'} |",'',
           '## 選別パラメータ','','| 項目 | 値 |','|---|---|']
    lines += [f'| {k} | {v} |' for k,v in condition['selection']['parameters'].items()]
    if not condition['selection']['parameters']:lines+=['| 性能カット | なし。計算可能な値を使用 |']
    if effective['analysis']=='position_reconstruction':
        lines += ['','## 再構成condition','','| 名前 | 関数 | 版 | パラメータ |','|---|---|---|---|']
        lines += [f"| {m['name']} | {m['function']} | {m['version']} | {m['parameters'] or 'なし'} |" for m in condition['reconstruction']]
    lines += ['','## 描画オプション','','| 項目 | 値 |','|---|---|']
    lines += [f'| {k} | {v} |' for k,v in condition['plot'].items()]
    lines += ['','波高・Charge代表値と固定Leadingは品質カット前のイベント平均です。',
              '再構成のcommonは各condition内の2・3・4ch共通で、condition間で母集団・件数が異なる場合があります。',
              '詳細な識別情報・状態は [.internal/conditions.json](.internal/conditions.json)、件数と指紋は [.internal/validation.json](.internal/validation.json)。']
    return '\n'.join(lines+human_usage(validation))+'\n'


def human_plots(descriptions,suppressed,validation):
    lines=['# 図の説明','','使用条件は [CONDITIONS.md](CONDITIONS.md)。再描画は解析を再実行します。','']
    lines += human_usage(validation,detailed=True)
    if validation['reconstruction']:
        lines += ['## 再構成の母集団','','各図のcondition・ch数に対応する件数です。最低有効数に届かないサンプルは、',
                  '有効率には含み、統計とイベント分布からは除外します。異なるcondition同士のcommonではありません。','',
                  '| condition・ch数 | method_valid | common |','|---|---:|---:|']
        lines += [f"| {name} | {v['valid']} | {v['common_valid']} |" for name,v in validation['reconstruction'].items()]
        lines += ['']
    for name,spec in descriptions.items():
        lines += [f'## {name}','',f'[{name}]({name})','',spec['purpose'],'',
                  f"- 集計：{spec['operation']}",f"- 母集団：{spec['population']}",f"- 定義：{spec['notes']}",'']
        lines += ['- 図内注記：'+text for text in spec.get('annotation',[])]
        for i,p in enumerate(spec['panels'],1):
            units=dict(points='点数',samples='サンプル数',events='イベント数')
            series=', '.join(f"{s['label']} ({units.get(s.get('entries_unit'),'件数')}={s['entries']}, 色={s.get('color')})" for s in p['series'])
            lines += [f"- パネル{i}：{p['title']}。横軸 {p['x_axis']}、縦軸 {p['y_axis']}。{series}",
                      f"  表示範囲：X={p['x_range']}、Y={p['y_range']}、色={p['color_range']}。誤差棒={p.get('error_bars','なし')}。"]
            if p.get('decorations'):lines += ['  補助表示：'+', '.join(d['kind'] for d in p['decorations'])+'。']
            for s in p['series']:
                if s.get('contributing_samples') is not None:
                    c=s['contributing_samples']
                    lines += [f"  {s['label']}の寄与サンプル数：合計{c['total']}、1点あたり{c['minimum']}〜{c['maximum']}。"]
        lines.append('')
    if suppressed:lines += ['## 省略した処理・図','']+['- '+s for s in suppressed]+['']
    return '\n'.join(lines)+'\n'


def prepare_request(reader,analysis,conditions,tag,geometry_path=None,sample_ids=None,event_ids=None,channel=1,axis=None):
    pixels,geometry=load_geometry(reader.run,geometry_path,reconstruction=analysis=='position_reconstruction')
    source=fingerprint(conditions,geometry);stat=reader.path.stat()
    identity=dict(path=str(reader.path),uuid=reader.uuid,bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,
              extraction_config=reader.config,extraction_provenance=reader.provenance)
    request=dict(analysis=analysis,tag=tag,conditions=conditions,input=identity,geometry=geometry,
             selected_samples=sample_ids,selected_events=event_ids,source_sha256=source,channel=channel,axis=axis)
    signature=hashlib.sha256(json.dumps(native(request),sort_keys=True,allow_nan=False).encode()).hexdigest()
    request["signature"]=signature
    return request,pixels,stat


def run_analysis(input_path,analysis,conditions,tag=None,output_dir=None,geometry_path=None,sample_ids=None,event_ids=None,
                 channel=1,axis=None,resume=False,allow_partial=False):
    if analysis not in ANALYSES:raise ValueError(f'Unknown standalone analysis: {analysis}')
    if tag is not None and (not tag or Path(tag).name!=tag or tag in ('.','..')):raise ValueError('tag must be one directory name')
    if output_dir is None and tag is None:raise ValueError('Specify --tag or --output-dir')
    if channel not in (1,2,3,4):raise ValueError('channel must be 1..4')
    with FeatureReader(input_path) as reader:
        if not allow_partial and not reader.provenance['all_input_events']:raise ValueError('Partial feature requires --allow-partial-input')
        output=Path(output_dir).absolute() if output_dir else PROJECT/'results'/reader.run/analysis/tag
        request,pixels,stat=prepare_request(reader,analysis,conditions,tag or output.name,geometry_path,sample_ids,event_ids,channel,axis)
        source=request['source_sha256'];geometry=request['geometry'];signature=request['signature']
        if output.exists():
            if not resume:raise FileExistsError(output)
            saved=output/'.internal/conditions.json'
            if not saved.is_file() or json.loads(saved.read_text()).get('signature')!=signature:
                raise ValueError(f'Existing tag has different or unverifiable input, conditions or code: {output}')
            if completed(output,signature):print('Skipped complete:',output);return output
            shutil.rmtree(output)
        output.parent.mkdir(parents=True,exist_ok=True)
        for stale in output.parent.glob('.'+output.name+'.partial_*'):
            record=stale/'.internal/conditions.json'
            if record.is_file() and json.loads(record.read_text()).get('signature')==signature:shutil.rmtree(stale)
        work=Path(tempfile.mkdtemp(prefix='.'+output.name+'.partial_',dir=output.parent));internal=work/'.internal';internal.mkdir()
        effective=dict(request,signature=signature,created_utc=datetime.now(timezone.utc).isoformat(),status='processing')
        write_json(internal/'conditions.json',effective)
        try:
            records,validation=summarize(reader,conditions,pixels if analysis=='position_reconstruction' else None,sample_ids,event_ids)
            plots=FeaturePlots(work,reader,conditions,records,pixels if analysis=='position_reconstruction' else None,analysis,geometry,channel,axis,validation['mean_usage'])
            plots.accumulate(sample_ids,event_ids);descriptions,entries,suppressed=plots.draw()
            if {p.name for p in work.glob('*.png')}!=set(descriptions):raise ValueError('PNG/catalog mismatch')
            if stat.st_size!=reader.path.stat().st_size or stat.st_mtime_ns!=reader.path.stat().st_mtime_ns:raise ValueError('Input changed during analysis')
            if source!=fingerprint(conditions,geometry):raise ValueError('Code/config changed during analysis')
            status='geometry_not_configured' if analysis=='position_reconstruction' and pixels is None else 'not_applicable' if not descriptions else 'evaluated_partial' if suppressed else 'evaluated'
            effective['status']=status
            for name,spec in descriptions.items():spec['sha256']=hashlib.sha256((work/name).read_bytes()).hexdigest()
            validation.update(plots.usage_summary())
            validation.update(status=status,histogram_entries=entries,suppressed=suppressed,plots=len(descriptions),input_unchanged=True)
            write_json(internal/'conditions.json',effective);write_json(internal/'validation.json',validation)
            write_json(internal/'plot_descriptions.json',dict(schema_version=2,plots=descriptions))
            (work/'CONDITIONS.md').write_text(human_conditions(effective,validation))
            (work/'PLOT.md').write_text(human_plots(descriptions,suppressed,validation))
            write_json(internal/'COMPLETE',dict(signature=signature,status=status,events=validation['events'],samples=validation['samples']))
            if output.exists():raise FileExistsError(output)
            work.rename(output)
        except BaseException as error:
            write_json(internal/'failure.json',dict(error=str(error),complete=False));raise
        print('Saved',status,output);return output


def pair(text):
    try:
        values=[float(v) for v in text.split(':')]
        if len(values)!=2 or not np.isfinite(values).all() or values[0]>=values[1]:raise ValueError()
        return values
    except ValueError as error:raise argparse.ArgumentTypeError('Expected finite LOW:HIGH') from error


class RangeArgumentParser(argparse.ArgumentParser):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,allow_abbrev=False,**kwargs)

    def _parse_optional(self, arg_string):
        if arg_string.startswith('-') and ':' in arg_string:
            try:
                pair(arg_string)
                return None
            except argparse.ArgumentTypeError:
                pass
        return super()._parse_optional(arg_string)


def add_common_arguments(parser):
    parser.add_argument('--conditions-file',type=Path,default=DEFAULTS)
    parser.add_argument('--selection',help='Named selection function; app default if omitted')
    parser.add_argument('--reconstruction',nargs='+',help='Named reconstruction functions; default voltage voltage_squared charge')
    parser.add_argument('--samples');parser.add_argument('--events')
    parser.add_argument('--geometry','--electrodes',dest='geometry',type=Path)
    parser.add_argument('--channel',type=int,choices=range(1,5),default=1);parser.add_argument('--axis',choices=['x','y'])
    parser.add_argument('--individual-plots',action='store_true')
    parser.add_argument('--annotations',action='store_true',help='Show detailed figure footer annotations')
    for name in ('x-range','y-range','color-range','voltage-zoom','charge-zoom'):parser.add_argument('--'+name,type=pair)
    for name in ('voltage-bin-width','charge-bin-width','voltage-zoom-bin-width','charge-zoom-bin-width'):parser.add_argument('--'+name,type=float)
    parser.add_argument('--bins',type=int);parser.add_argument('--dpi',type=int)
    parser.add_argument('--allow-partial-input',action='store_true')


def composed(args,analysis):
    selection=args.selection or ('all_events' if analysis in ('scan_amplitude','scan_xy_maps','threshold_histograms','electrode_voltage_overlay') else 'amplitude8')
    names=('individual_plots','annotations','x_range','y_range','color_range','voltage_zoom','charge_zoom','voltage_bin_width','charge_bin_width',
           'voltage_zoom_bin_width','charge_zoom_bin_width','bins','dpi')
    return compose(args.conditions_file,selection,args.reconstruction,{n:getattr(args,n,None) for n in names})


def main(default_analysis=None,argv=None):
    parser=RangeArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path,help='Feature ROOT schema 2')
    parser.add_argument('--analysis',choices=ANALYSES,default=default_analysis,required=default_analysis is None)
    parser.add_argument('--tag');parser.add_argument('--output-dir',type=Path);parser.add_argument('--resume',action='store_true')
    add_common_arguments(parser);args=parser.parse_args(argv)
    try:
        run_analysis(args.input,args.analysis,composed(args,args.analysis),args.tag,args.output_dir,args.geometry,ids(args.samples),ids(args.events),
                     args.channel,args.axis,args.resume,args.allow_partial_input)
    except Exception as error:parser.exit(1,str(error)+'\n')
    return 0


if __name__=='__main__':raise SystemExit(main())
