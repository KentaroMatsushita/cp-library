#!/usr/bin/env python3
"""Check local documentation links and the publication boundary."""
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit, unquote
import json
import argparse
import re
from library import sources, SUPPORT_FILES
from bundle import Bundler, source_lines

parser=argparse.ArgumentParser()
parser.add_argument('--site',default='_site')
args=parser.parse_args()
root=Path(args.site).resolve()
class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links=[]
        self.viewers=[]
        self.builders=[]
        self.code=[]
        self.in_code=False
        self.bundle=[]
        self.in_bundle=False
        self.download=None
        self.toggle={}
    def handle_starttag(self,tag,attrs):
        attributes=dict(attrs)
        if 'data-code-viewer' in attributes: self.viewers.append(attributes)
        if 'data-bundle-builder' in attributes: self.builders.append(attributes)
        if 'data-download' in attributes: self.download=attributes['href']
        if 'data-bundle-toggle' in attributes: self.toggle=attributes
        if tag=='code' and attributes.get('id')=='source': self.in_code=True
        if tag=='template' and 'data-alternate-code' in attributes:
            self.alternate_mode=attributes['data-alternate-code']
            self.in_bundle=True
        for k,v in attrs:
            if k in ('href','src','data-bundle','data-source','data-index') and v: self.links.append(v)
    def handle_endtag(self,tag):
        if tag=='code': self.in_code=False
        if tag=='template': self.in_bundle=False
    def handle_data(self,data):
        if self.in_code: self.code.append(data)
        if self.in_bundle: self.bundle.append(data)

failures=[]
builder_indexes=[]
for page in root.rglob('*.html'):
    p=Links();p.feed(page.read_text())
    for builder in p.builders:
        target=(page.parent/unquote(urlsplit(builder['data-index']).path)).resolve()
        assert target.is_relative_to(root) and target.is_file(), f'Invalid builder index: {page}'
        builder_indexes.append(target)
    for viewer in p.viewers:
        start_bundled=viewer['data-source'] in ('../source/geometry/float/base.hpp','../source/geometry/integer/base.hpp')
        initial, alternate=('bundle','source') if start_bundled else ('source','bundle')
        assert viewer.get('data-initial-mode')==initial and p.alternate_mode==alternate, f'Incorrect initial view: {page}'
        assert p.toggle.get('aria-pressed')==str(start_bundled).lower(), f'Incorrect Bundle toggle: {page}'
        assert p.download==viewer['data-'+initial], f'Download differs from displayed Code: {page}'
        original=(page.parent/unquote(urlsplit(viewer['data-source']).path)).resolve()
        assert original.is_relative_to(root/'source') and original.is_file(), f'Invalid source: {page}'
        target=(page.parent/unquote(urlsplit(viewer['data-bundle']).path)).resolve()
        assert target.is_relative_to(root/'bundle') and target.is_file(), f'Invalid Bundle: {page}'
        bundle=target.read_text()
        code={initial:''.join(p.code), alternate:''.join(p.bundle)}
        assert code['source']==original.read_text(), f'Embedded source differs from download: {page}'
        assert code['bundle']==bundle, f'Embedded Bundle differs from download: {page}'
        forbidden=re.compile(r'^\s*#\s*(?:pragma\s+(?:push_macro|pop_macro)\b|define\s+CP_LIBRARY_BUNDLE_)')
        assert not any(line.directive and forbidden.match(line.visible) for line in source_lines(bundle)), f'Old scaffolding in Bundle: {page}'
    for link in p.links:
        url=urlsplit(link)
        if url.scheme or url.netloc or not url.path: continue
        target=(page.parent/unquote(url.path)).resolve()
        if not target.is_relative_to(root) or not target.exists(): failures.append((str(page.relative_to(root)),link))
published={p.relative_to(root/'source').as_posix() for p in (root/'source').rglob('*') if p.is_file()}
assert published==set(sources())|set(SUPPORT_FILES), 'Published sources differ from the explicit allowlist'
assert not failures, failures
manifest=json.loads((root/'manifest.json').read_text())
assert set(manifest['sources'])|set(manifest['support_files'])==published
bundled={p.relative_to(root/'bundle').as_posix() for p in (root/'bundle').rglob('*') if p.is_file()}
assert bundled==set(sources())==set(manifest['bundle_files']), 'Bundle files differ from the explicit allowlist'
assert len(builder_indexes)==1 and (root/'combine.html').is_file(), 'Missing combined-copy page'
data=json.loads(builder_indexes[0].read_text())
expected=set(sources())|{p for p in SUPPORT_FILES if not p.endswith('LICENSE')}
assert data['version']==1 and set(data['files'])==expected, 'Builder recipes exceed publication boundary'
assert len(data['entries'])==len(sources()) and {e['path'] for e in data['entries']}==set(sources()), 'Invalid builder selection list'
bundler=Bundler()
assert all(data['files'][p]==bundler.browser_recipe(p) for p in expected), 'Stale builder recipes'
print(f'Documentation links and allowlist passed: {len(manifest["sources"])} sources and {len(SUPPORT_FILES)} support files.')
