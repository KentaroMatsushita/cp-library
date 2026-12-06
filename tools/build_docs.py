#!/usr/bin/env python3
"""Dependency-free static documentation builder. Only allowlisted sources are copied."""
import argparse
import html
import json
from pathlib import Path
import re
import shutil
import hashlib
from urllib.parse import quote
from library import ROOT, catalog, sources, fingerprint, SUPPORT_FILES
from bundle import Bundler

parser=argparse.ArgumentParser()
parser.add_argument('--output',default='_site')
args=parser.parse_args()
out=Path(args.output).resolve()
out.mkdir(parents=True,exist_ok=True)
old_manifest_path=out/'manifest.json'
old_manifest=json.loads(old_manifest_path.read_text()) if old_manifest_path.is_file() else {}
files=sources()
bundler=Bundler()
dependencies={path: bundler.direct_dependencies(path) for path in files}
required_by={path: [] for path in files}
for path, deps in dependencies.items():
    for dep in deps:
        if dep in required_by:
            required_by[dep].append(path)
metadata=catalog()
geometry_api=json.loads((ROOT/'docs/geometry_api.json').read_text())
assert set(metadata)<=set(files), 'Catalog refers to a source outside the publication allowlist'
for src, item in metadata.items():
    for key in ('title','summary','complexity','contract','usage','tests'):
        assert key in item, (src,key)
    for test in item['tests']:
        assert (ROOT/test).is_file(), test
report_path=ROOT/'.verify-results/latest.json'
report=json.loads(report_path.read_text()) if report_path.exists() else {}
current=report.get('passed') and report.get('fingerprint')==fingerprint()
e=html.escape
asset_versions={name: hashlib.sha256((ROOT/'docs/assets'/name).read_bytes()).hexdigest()[:12]
                for name in ('style.css','main.js','bundle.js')}
def slug(path):
    return re.sub(r'[^A-Za-z0-9_-]', '_', path)+'-'+hashlib.sha256(path.encode()).hexdigest()[:8]+'.html'

# Remove only artifacts named by the previous generated manifest. This leaves
# unrelated files alone and keeps removed support headers out of publication.
def remove_old_artifact(directory, relative):
    boundary=(out/directory).resolve()
    target=(boundary/relative).resolve()
    if not target.is_relative_to(boundary):
        raise ValueError('Invalid path in the previous documentation manifest')
    if target.is_file(): target.unlink()

old_sources=set(old_manifest.get('sources',[]))
old_support=set(old_manifest.get('support_files',[]))
for stale in (old_sources|old_support)-(set(files)|set(SUPPORT_FILES)):
    remove_old_artifact('source',stale)
for stale in old_sources-set(files):
    remove_old_artifact('bundle',stale)
    remove_old_artifact('library',slug(stale))
def status(path):
    if path not in metadata: return '未レビュー', 'pending'
    tests=metadata[path]['tests']
    if tests and current and all(t in report.get('tests',[]) for t in tests): return 'テスト対象・成功', 'passed'
    if tests: return 'テスト結果なし／更新後未実行', 'pending'
    return '説明あり・未テスト', 'pending'

def layout(title,body,prefix='',builder=False):
    extra=f'<script src="{prefix}assets/bundle.js?v={asset_versions["bundle.js"]}" defer></script>' if builder else ''
    return f'''<!doctype html><html lang="ja"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{e(title)} · cp_library</title>
<link rel="stylesheet" href="{prefix}assets/style.css?v={asset_versions['style.css']}"></head><body>
<header><a class="brand" href="{prefix}index.html">cp<span>_</span>library</a><nav><a href="{prefix}index.html">ライブラリ一覧</a><a href="{prefix}combine.html">まとめてコピー</a><a href="{prefix}guide.html">使い方・検証</a><a href="https://github.com/KentaroMatsushita/cp-library">GitHub ↗</a></nav></header>
<main>{body}</main><footer>cp_library</footer>
<script src="{prefix}assets/main.js?v={asset_versions['main.js']}" defer></script>{extra}</body></html>'''

def category(path):
    parts=path.split('/')
    if parts[0]=='geometry':
        return '/'.join(parts[:2])
    return parts[0] if len(parts)>1 else 'template'

def geometry_reference(path):
    if category(path) not in ('geometry/float','geometry/integer'):
        return ''
    name=Path(path).stem
    exact=category(path)=='geometry/integer'
    kind='integer' if exact else 'float'
    rows=geometry_api[name]+geometry_api.get(f'{name}_{kind}',[])
    geo='ExactGeometry<>' if exact else 'RealGeometry<double>'
    intro=('N・M は入力サイズです。幾何の計算量は分数の算術・比較回数を表します。'
           '分数の演算・比較の M は整数の絶対値を表します。' if exact
           else 'N・M は入力する点や制約の数です。')
    out='<section id="functions"><h2>関数リファレンス</h2><p>'+intro+'</p>'
    out+=f'<pre><code>namespace cg = cp_geometry;\nusing Geo = cg::{e(geo)};</code></pre>'
    out+='<div class="api-table"><table><thead><tr><th>関数</th><th>計算量</th><th>使い方</th></tr></thead><tbody>'
    for function, complexity, description, example in rows:
        out+=(f'<tr><th scope="row"><code>{e(function)}</code></th><td>{e(complexity)}</td>'
              f'<td>{e(description)}<br><code>{e(example)}</code></td></tr>')
    return out+'</tbody></table></div></section>'

groups={}
for path in files: groups.setdefault(category(path),[]).append(path)
verified=sum(status(p)[1]=='passed' for p in files)
body=f'''<h1>cp_library</h1>
<p>競技プログラミング用の C++ ライブラリ。</p>
<p><a href="combine.html">複数のファイルを選んで、依存込みでまとめてコピー</a></p>
<section class="catalog"><aside><h2>カテゴリ</h2>{''.join(f'<a href="#cat-{e(k)}">{e(k)} <span>{len(v)}</span></a>' for k,v in groups.items())}</aside><div>
<label class="search">ライブラリを探す<input id="search" type="search" placeholder="名前・用途・ファイル名で検索" autocomplete="off"></label>
<label class="filter"><input id="documented" type="checkbox"> 現在のテストで確認したものだけ表示</label>
<p class="verification-note">テスト状況・前提条件・使い方は各ファイルのページに記載しています。</p><p id="empty" hidden>該当するライブラリがありません。</p>'''
for group, paths in groups.items():
    if group=='geometry/float':
        body+='<span id="cat-geometry"></span>'
    body+=f'<section class="group" id="cat-{e(group)}"><h2>{e(group)}</h2><ul>'
    for path in paths:
        item=metadata.get(path,{})
        title=item.get('title',Path(path).stem)
        text=item.get('summary','既存実装の目録。説明・コードレビュー・テストは未整備です。')
        label,cls=status(path)
        body+=f'''<li class="entry" data-documented="{int(cls=='passed')}" data-search="{e((path+' '+title+' '+text).lower())}"><a href="library/{slug(path)}"><span class="entry-name">{e(title)}</span> <code>({e(path)})</code> <span class="badge {cls}">{e(label)}</span></a></li>'''
    body+='</ul></section>'
body+='</div></section>'
(out/'index.html').write_text(layout('ライブラリ一覧',body),encoding='utf-8')
(out/'library').mkdir(exist_ok=True)
for path in files:
    source=(ROOT/path).read_text(errors='replace')
    item=metadata.get(path,{})
    title=item.get('title',Path(path).stem)
    label,cls=status(path)
    body=f'<p class="breadcrumb"><a href="../index.html">ライブラリ</a> / {e(category(path))}</p><article><h1>{e(path)}</h1><p class="source-title">{e(title)} <span class="badge {cls}">{e(label)}</span></p>'
    include=f'#include "{path}"'
    body+=f'<ul class="source-meta"><li><a href="https://github.com/KentaroMatsushita/cp-library/blob/main/{quote(path)}">View this file on GitHub</a></li><li>Include: <code>{e(include)}</code></li></ul>'
    body+=f'<p><a href="../combine.html?file={quote(path)}">他のファイルとまとめてコピー</a></p>'
    if category(path).startswith('geometry/'):
        body+='<p><a href="#functions">関数リファレンス</a> · <a href="#source-code">コード</a></p>'
    if path.startswith('geometry/float/') or path=='data_structure/kd_tree.hpp':
        body+='<p>座標型を選べます：<a href="../guide.html#geometry-scalars">有理数・long double・__float128 の使い方</a>。</p>'
    if item:
        body+=f'<p class="lead">{e(item["summary"])}</p><h2>計算量</h2><p>{e(item["complexity"])}</p><h2>前提条件・戻り値</h2><p>{e(item["contract"])}</p><h2>使い方</h2><pre><code>{e(item["usage"])}</code></pre>'
        for filename in item.get('details', [item['detail']] if 'detail' in item else []):
            detail=(ROOT/'docs'/filename).resolve()
            assert detail.is_relative_to((ROOT/'docs').resolve())
            body+=detail.read_text()
        body+='<h2>検証対象</h2>'
        if item['tests']:
            body+='<ul>'+''.join(f'<li><a href="../tests/{quote(Path(t).name)}.html">{e(t)}</a></li>' for t in item['tests'])+'</ul>'
        else: body+='<p>動作テストはまだ登録されていません。説明の整備と動作検証は区別しています。</p>'
    else:
        body+='<p class="notice">既存実装の目録です。コードを読んだ説明の整備・レビュー・テストは未完了です。ファイル名だけから API の意味や計算量を推定していません。</p>'
        comments=[s.strip().lstrip('/ *') for s in source.splitlines()[:50] if s.strip().startswith(('//',' *'))]
        if comments: body+='<h2>ソースに記載されたコメント</h2><pre>'+e('\n'.join(comments))+'</pre>'
    result=bundler.bundle(path)
    body+='<div class="dependency-links">'
    if dependencies[path]:
        body+='<section><h2>Depends on</h2><ul>'
        for dep in dependencies[path]:
            href=slug(dep) if dep in files else '../source/'+quote(dep)
            body+=f'<li><a href="{href}">{e(dep)}</a></li>'
        body+='</ul></section>'
    if required_by[path]:
        body+='<section><h2>Required by</h2><ul>'
        body+=''.join(f'<li><a href="{slug(dep)}">{e(dep)}</a></li>' for dep in required_by[path])
        body+='</ul></section>'
    body+='</div><h2 id="source-code">Code</h2>'
    if result.unresolved:
        body+='<p class="notice">Bundle に展開できない依存: '+e(', '.join(result.unresolved))+'。必要なコードは別途用意してください。</p>'
    start_bundled=path in ('geometry/float/base.hpp','geometry/integer/base.hpp')
    mode, alternate=('bundle','source') if start_bundled else ('source','bundle')
    shown, hidden=(result.code,source) if start_bundled else (source,result.code)
    label='Unbundle' if start_bundled else 'Bundle'
    body+=f'''<div data-code-viewer data-initial-mode="{mode}" data-source="../source/{quote(path)}" data-bundle="../bundle/{quote(path)}">
<p class="code-download"><a href="../{mode}/{quote(path)}" data-download download>Download</a></p>
<div class="code-box"><div class="code-actions"><button type="button" class="code-copy-btn" data-copy="source">Copy</button><button type="button" class="code-bundle-btn" data-bundle-toggle aria-pressed="{str(start_bundled).lower()}" aria-controls="source">{label}</button></div>
<pre tabindex="0"><code id="source">{e(shown)}</code></pre></div><p class="code-status" role="status" aria-live="polite"></p>
<template data-alternate-code="{alternate}">{e(hidden)}</template></div>'''
    body+=geometry_reference(path)+'</article>'
    (out/'library'/slug(path)).write_text(layout(title,body,'../'),encoding='utf-8')
    target=out/'source'/path
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(source,encoding='utf-8')
    target=out/'bundle'/path
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(result.code,encoding='utf-8')
for old, new in (('geometry/base.hpp','geometry/float/base.hpp'),
                 ('geometry/rational.hpp','geometry/integer/base.hpp')):
    target=slug(new)
    redirect=(f'<!doctype html><html lang="ja"><meta charset="utf-8">'
              f'<meta http-equiv="refresh" content="0; url={target}"><title>基本幾何テンプレート</title>'
              f'<a href="{target}">基本幾何テンプレートを開く</a></html>')
    (out/'library'/slug(old)).write_text(redirect,encoding='utf-8')
for path in SUPPORT_FILES:
    target=out/'source'/path
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(ROOT/path,target)
(out/'tests').mkdir(exist_ok=True)
for test in sorted((ROOT/'verify').glob('*.test.cpp')):
    body=f'<article><h1>{e(test.name)}</h1><p>公開テストの実装。固定シードで再現可能な検証を行います。</p><pre><code>{e(test.read_text())}</code></pre></article>'
    (out/'tests'/(test.name+'.html')).write_text(layout(test.name,body,'../'),encoding='utf-8')
data={'version':1,'entries':[{'path':path,'title':metadata.get(path,{}).get('title',Path(path).stem)} for path in files],
      'files':{path:bundler.browser_recipe(path) for path in sorted(set(files)|set(SUPPORT_FILES))
               if Path(path).suffix in ('.cpp','.hpp','.h') or Path(path).name in ('maxflow','internal_queue')}}
data_text=json.dumps(data,ensure_ascii=False,separators=(',',':'))
(out/'bundle-data.json').write_text(data_text,encoding='utf-8')
data_hash=hashlib.sha256(data_text.encode()).hexdigest()[:12]
builder_body=f'''<article><h1>まとめてコピー</h1>
<p>使うファイルを選ぶと、共通の依存を一度だけ含むコードにまとめます。生成したコードを1本だけ貼り付けてください。</p>
<section id="bundle-builder" data-bundle-builder data-index="bundle-data.json?v={data_hash}">
<div class="bundle-output-actions"><button type="button" id="bundle-copy" data-copy="combined-source" disabled>Copy</button>
<a id="bundle-download" class="bundle-download" download="cp-library-bundle.hpp" aria-disabled="true">Download</a><span id="bundle-summary"></span></div>
<p id="bundle-message" class="code-status" role="status" aria-live="polite">読み込み中...</p>
<div class="bundle-picker"><div><label class="search" for="bundle-search">ファイルを探す</label>
<input id="bundle-search" class="bundle-search" type="search" placeholder="名前・用途・ファイル名" autocomplete="off">
<ul id="bundle-files" class="bundle-files" aria-label="ライブラリの選択"></ul></div>
<div><h2>選択中</h2><ol id="bundle-selected" class="bundle-selected"></ol>
<div class="bundle-tools"><button type="button" id="bundle-preset">半平面＋有向直線</button><button type="button" id="bundle-clear">選択を解除</button></div>
<label class="bundle-include-option"><input id="bundle-includes" type="checkbox" checked> 標準ヘッダを含める</label>
<p class="notice">標準ヘッダを省く場合は必要なヘッダを先に読み込んでください。__float128 の数学関数には quadmath.h が必要です。</p>
<details id="bundle-required" hidden><summary>先に読み込むヘッダ</summary><pre id="bundle-required-code"></pre></details>
</div></div>
<h2>Code</h2><pre><code id="combined-source"></code></pre></section></article>'''
(out/'combine.html').write_text(layout('まとめてコピー',builder_body,builder=True),encoding='utf-8')

guide=(ROOT/'docs/guide.html').read_text()+(ROOT/'docs/scalar_types.html').read_text()
report_text=f'現在のソースに一致するテスト成功結果があります。実行時刻: {report.get("completed_at","")}' if current else '現在のソースに一致するテスト結果がありません。テストを実行すると表示が更新されます。'
(out/'guide.html').write_text(layout('使い方・検証',f'<article><h1>使い方・検証</h1><p class="notice">{e(report_text)}</p>{guide}</article>'),encoding='utf-8')
shutil.copytree(ROOT/'docs/assets',out/'assets',dirs_exist_ok=True)
(out/'.nojekyll').touch()
(out/'manifest.json').write_text(json.dumps({'sources':files,'support_files':list(SUPPORT_FILES),'bundle_files':files,'documented':sorted(metadata),'verified':verified,'fingerprint':fingerprint()},ensure_ascii=False,indent=2),encoding='utf-8')
print(f'Built {len(files)} source pages; {len(metadata)} documented; {verified} covered by current passing tests -> {out}')
