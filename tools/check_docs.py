#!/usr/bin/env python3
"""Check local documentation links and the publication boundary."""
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit, unquote
import json
import argparse
from library import sources, SUPPORT_FILES

parser=argparse.ArgumentParser()
parser.add_argument('--site',default='_site')
args=parser.parse_args()
root=Path(args.site).resolve()
class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links=[]
        self.viewers=[]
        self.code=[]
        self.in_code=False
        self.download=None
        self.modes={}
    def handle_starttag(self,tag,attrs):
        attributes=dict(attrs)
        if 'data-code-viewer' in attributes: self.viewers.append(attributes)
        if 'data-download' in attributes: self.download=attributes['href']
        if 'data-code-mode' in attributes:
            self.modes[attributes['data-code-mode']]=attributes.get('aria-pressed')
        if tag=='code' and attributes.get('id')=='source': self.in_code=True
        for k,v in attrs:
            if k in ('href','src','data-bundle','data-source') and v: self.links.append(v)
    def handle_endtag(self,tag):
        if tag=='code': self.in_code=False
    def handle_data(self,data):
        if self.in_code: self.code.append(data)

failures=[]
for page in root.rglob('*.html'):
    p=Links();p.feed(page.read_text())
    for viewer in p.viewers:
        assert viewer.get('data-initial-mode')=='bundle', f'Initial mode is not Bundle: {page}'
        assert p.modes=={'source':'false','bundle':'true'}, f'Incorrect selected mode: {page}'
        assert p.download==viewer['data-bundle'], f'Download differs from displayed Bundle: {page}'
        target=(page.parent/unquote(urlsplit(viewer['data-bundle']).path)).resolve()
        assert target.is_relative_to(root/'bundle') and target.is_file(), f'Invalid Bundle: {page}'
        assert ''.join(p.code)==target.read_text(), f'Displayed Bundle differs from download: {page}'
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
print(f'Documentation links and allowlist passed: {len(manifest["sources"])} sources and {len(SUPPORT_FILES)} support files.')
