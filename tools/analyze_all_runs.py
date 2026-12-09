#!/usr/bin/env python3
"""Run standalone apps across feature files, resuming only within an identical tag."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import json
from pathlib import Path
import subprocess
import threading

from feature_reader import FeatureReader
from feature_plot_support import kind_and_axis
from analyze_features import (ANALYSES,PROJECT,RangeArgumentParser,add_common_arguments,composed,ids,
                              prepare_request,completed,write_json)
import numpy as np


def main(argv=None):
    parser=RangeArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=PROJECT/'data/features')
    parser.add_argument('--feature-condition',default='linear_cfd50_v1')
    parser.add_argument('--runs',nargs='+');parser.add_argument('--analyses',nargs='+',choices=ANALYSES)
    parser.add_argument('--tag',required=True);parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--results-dir',type=Path,default=PROJECT/'results');parser.add_argument('--report-dir',type=Path)
    parser.add_argument('--selection-for',action='append',default=[],metavar='APP=CONDITION')
    add_common_arguments(parser);args=parser.parse_args(argv)
    try:
        if args.jobs<1 or Path(args.tag).name!=args.tag or args.tag in ('.','..'):raise ValueError('Invalid jobs or tag')
        overrides={}
        for value in args.selection_for:
            app,sep,condition=value.partition('=')
            if sep!='=' or app not in ANALYSES or not condition or app in overrides:raise ValueError('Expected unique APP=CONDITION')
            overrides[app]=condition
        exclusions=json.loads((PROJECT/'config/run_exclusions.json').read_text())['excluded_runs']
        tasks=[];seen=set();resolved_conditions={}
        for path in sorted(args.input_dir.glob('*.root')):
            with FeatureReader(path,index_events=False) as reader:
                if reader.config['condition_name']!=args.feature_condition or reader.run in exclusions:continue
                if args.runs and reader.run not in args.runs:continue
                if reader.run in seen:raise ValueError(f'Duplicate feature for Run: {reader.run}')
                if not args.allow_partial_input and not reader.provenance['all_input_events']:raise ValueError(f'Partial feature input: {path}')
                seen.add(reader.run)
                kind,_=kind_and_axis(np.array([s['position'] for s in reader.samples.values()]))
                analyses=args.analyses or (['scan_xy_maps','propagation_xy_maps','position_reconstruction'] if kind=='xy' else
                                          ['scan_amplitude','propagation_scan','position_reconstruction'])
                if len(set(analyses))!=len(analyses):raise ValueError('Duplicate app')
                for app in analyses:
                    if app not in resolved_conditions:
                        original=args.selection;args.selection=overrides.get(app,original)
                        resolved_conditions[app]=composed(args,app);args.selection=original
                    c=resolved_conditions[app];output=args.results_dir.absolute()/reader.run/app/args.tag
                    request,_,_=prepare_request(reader,app,c,args.tag,args.geometry,ids(args.samples),ids(args.events),args.channel,args.axis)
                    status='pending'
                    if output.exists():
                        saved=output/'.internal/conditions.json'
                        if not saved.is_file() or json.loads(saved.read_text()).get('signature')!=request['signature']:
                            raise ValueError(f'Same tag conflicts with existing conditions/code: {output}')
                        if completed(output,request['signature']):status='skipped_complete'
                    executable=PROJECT/'bin'/app
                    if not executable.is_file():raise ValueError(f'Build the app first: make bin/{app}')
                    command=[str(executable),str(path.resolve()),'--tag',args.tag,'--output-dir',str(output),'--resume',
                             '--conditions-file',str(args.conditions_file.resolve()),'--selection',c['selection']['name'],
                             '--reconstruction',*[m['name'] for m in c['reconstruction']],'--channel',str(args.channel)]
                    for key in ('samples','events','geometry','axis','bins','dpi','voltage_bin_width','charge_bin_width','voltage_zoom_bin_width','charge_zoom_bin_width'):
                        value=getattr(args,key,None)
                        if value is not None:command+=['--'+key.replace('_','-'),str(value.resolve() if key=='geometry' else value)]
                    for key in ('x_range','y_range','color_range','voltage_zoom','charge_zoom'):
                        value=getattr(args,key,None)
                        if value is not None:command += ['--'+key.replace('_','-')+'='+':'.join(map(str,value))]
                    if args.individual_plots:command+=['--individual-plots']
                    if args.annotations:command+=['--annotations']
                    if args.allow_partial_input:command+=['--allow-partial-input']
                    tasks.append(dict(run=reader.run,analysis=app,output=str(output),status=status,command=command,
                                      signature=request['signature'],selection=c['selection']['name']))
        if args.runs and set(args.runs)-seen-set(exclusions):raise ValueError('Requested Runs have no matching feature: '+', '.join(sorted(set(args.runs)-seen-set(exclusions))))
        if not tasks:raise ValueError('No matching feature inputs/tasks')
        report=(args.report_dir or args.results_dir/'all_runs'/args.tag).absolute();internal=report/'.internal'
        old=internal/'status.json'
        if report.exists() and (not old.is_file() or json.loads(old.read_text()).get('schema_version')!=2):raise ValueError(f'Unrecognized existing batch directory: {report}')
        internal.mkdir(parents=True,exist_ok=True)
        marker=internal/'COMPLETE'
        if marker.exists():marker.unlink()
        lock=threading.Lock()
        state=dict(schema_version=2,tag=args.tag,feature_condition=args.feature_condition,jobs=args.jobs,excluded_runs=exclusions,
                   conditions=resolved_conditions,tasks=tasks,status='running')
        def save_unlocked():
            write_json(internal/'status.json.tmp',state);(internal/'status.json.tmp').replace(internal/'status.json')
            lines=['# 各appの実行状況','','一括実行は各appを呼ぶだけです。','','| Run | app | 状態 | 評価状態 | 結果 |','|---|---|---|---|---|']
            lines += [f"| {t['run']} | {t['analysis']} | {t['status']} | {t.get('calculation_status','')} | [{t['analysis']}]({t['output']}/PLOT.md) |" for t in tasks]
            (report/'PLOT.md').write_text('\n'.join(lines)+'\n')
            human=['# 一括実行の使用条件','',f'tag: `{args.tag}`、feature condition: `{args.feature_condition}`、並列数: {args.jobs}','',
                   '| app | 選別 | 再構成 |','|---|---|---|']
            human += [f"| {app} | {c['selection']['name']} | {', '.join(m['name'] for m in c['reconstruction']) if app=='position_reconstruction' else '対象外'} |" for app,c in resolved_conditions.items()]
            human += ['','各結果のCONDITIONS.mdに全ての実効値を記録します。詳細な管理情報は `.internal/status.json`。']
            (report/'CONDITIONS.md').write_text('\n'.join(human)+'\n')
        def save():
            with lock:save_unlocked()
        def execute(task):
            with lock:task["status"]="running"
            save()
            logfile=internal/(task['run']+'_'+task['analysis']+'.log')
            with logfile.open('w') as log:result=subprocess.run(task['command'],cwd=PROJECT,stdout=log,stderr=subprocess.STDOUT)
            completion=Path(task['output'])/'.internal/COMPLETE'
            calculation=json.loads(completion.read_text()).get('status') if completion.is_file() else None
            good=result.returncode==0 and completion.is_file() and completed(Path(task['output']),task['signature'])
            return dict(status='complete' if good else 'failed',returncode=result.returncode,calculation_status=calculation)
        for task in tasks:
            if task['status']=='skipped_complete':task['calculation_status']=json.loads((Path(task['output'])/'.internal/COMPLETE').read_text())['status']
        save()
        pending=[t for t in tasks if t['status']=='pending']
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures={pool.submit(execute,t):t for t in pending}
            for future in as_completed(futures):
                task=futures[future]
                try:
                    update=future.result()
                    with lock:task.update(update)
                except Exception as error:
                    with lock:task.update(status='failed',error=str(error))
                save();print(task['run'],task['analysis'],task['status'],flush=True)
        failed=any(t['status']=='failed' for t in tasks)
        omissions=any(t.get('calculation_status')!='evaluated' for t in tasks)
        state['status']='failed' if failed else 'complete_with_omissions' if omissions else 'complete';save()
        if not failed:write_json(marker,dict(status=state['status'],tasks=len(tasks)))
        print('Batch',state['status'],report);return int(failed)
    except Exception as error:parser.exit(1,str(error)+'\n')


if __name__=='__main__':raise SystemExit(main())
