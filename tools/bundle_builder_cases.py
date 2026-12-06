#!/usr/bin/env python3
"""Export deterministic Python bundler oracles for the browser executor."""
import argparse
import json
from pathlib import Path
import random
import tempfile
from bundle import Bundler, BundleError
from library import sources, SUPPORT_FILES

def group(name,bundler,paths,selections):
    data={'version':1,'files':{p:bundler.browser_recipe(p) for p in paths}}
    cases=[]
    for selected in selections:
        for keep in (True,False):
            case={'selected':selected,'keep':keep}
            try:
                result=bundler.bundle_many(selected,keep_system_includes=keep)
                case['expected']={key:getattr(result,key) for key in
                    ('code','dependencies','required_includes','unresolved')}
            except (BundleError,ValueError,KeyError) as error:
                case['error']=str(error)
            cases.append(case)
    return {'name':name,'data':data,'cases':cases}

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
bundler=Bundler()
entries=sources()
paths=sorted(set(entries)|{p for p in SUPPORT_FILES if not p.endswith('LICENSE')})
selections=[[p] for p in entries]
selections += [[],['geometry/float/base.hpp','geometry/float/directed_line_enumeration.hpp'],
    ['my_template.hpp','geometry/float/base.hpp','geometry/float/directed_line_enumeration.hpp'],
    ['geometry/float/base.hpp','geometry/float/base.hpp','geometry/float/base.hpp'],
    ['geometry/float/base.hpp','geometry/float/base.hpp'],
    ['geometry/integer/base.hpp','geometry/float/delaunay.hpp','data_structure/kd_tree.hpp'],
    ['heuristic/search.hpp','heuristic/beam_search.hpp','heuristic/search_common.hpp'],
    ['../../private.cpp'],['__proto__']]
randomizer=random.Random(840127)
selections += [randomizer.sample(entries,randomizer.randrange(2,6)) for _ in range(60)]
groups=[group('published',bundler,paths,selections)]
with tempfile.TemporaryDirectory(prefix='cp-browser-bundle-') as directory:
    root=Path(directory)
    fixtures={
        'once.hpp':'#pragma once\nint once_value=__LINE__;\n',
        'left.hpp':'#pragma once\n#include "once.hpp"\nint left_value;\n',
        'right.hpp':'#pragma once\n#include "once.hpp"\nint right_value;\n',
        'diamond.cpp':'#include "left.hpp"\n#include "right.hpp"\n',
        'off.cpp':'#if 0\n#include "once.hpp"\n#endif\n',
        'unknown.cpp':'#if OPTION\n#include "once.hpp"\n#endif\n',
        'branches.cpp':'#if OPTION\n#include "once.hpp"\n#else\n#include "once.hpp"\n#endif\n',
        'literals.cpp':'#if !(0)\n#include "once.hpp"\n#elif 1\n#include "right.hpp"\n#endif\n',
        'helper.hpp':'VALUE(3)\n',
        'repeated.cpp':'#define VALUE(x) int number=x;\n#include "helper.hpp"\n#undef VALUE\n',
        'text.cpp':'const char* text=R"tag(\n#include "private.hpp"\n</code></template><script>x</script>\n)tag";\n'
                   '/* #include "private.hpp" */\n#include \\\n"left.hpp" /* suffix */\n#include <vector>\n#include HEADER\n',
        'guard.hpp':'#ifndef FIXTURE_GUARD\n#define FIXTURE_GUARD\nint guarded_value;\n#endif\n',
        'guarded.cpp':'#if OPTION\n#include "guard.hpp"\n#endif\n',
        'private.cpp':'#error PRIVATE_DO_NOT_PUBLISH\n',
        'unresolved.cpp':'#include "private.cpp"\n#include <cmath>\n',
    }
    for path,body in fixtures.items(): (root/path).write_text(body)
    allowed=sorted(set(fixtures)-{'private.cpp'})
    choices=[[p] for p in allowed]
    choices += [['left.hpp','right.hpp'],['once.hpp','diamond.cpp'],['off.cpp','once.hpp'],
        ['unknown.cpp','once.hpp'],['branches.cpp','once.hpp'],['guarded.cpp','guard.hpp'],
        ['repeated.cpp','repeated.cpp'],['text.cpp','right.hpp'],['private.cpp'],[]]
    groups.append(group('lexical-conditional',Bundler(root,allowed),allowed,choices))
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps({'groups':groups},ensure_ascii=False,separators=(',',':')),encoding='utf-8')
print(f'Exported {sum(len(g["cases"]) for g in groups)} browser/Python parity cases.')
