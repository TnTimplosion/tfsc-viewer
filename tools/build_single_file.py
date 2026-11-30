#!/usr/bin/env python3
"""Inline css/ and js/ into one self-contained HTML file: dist/tfsc_viewer.html.

    python tools/build_single_file.py

The result has no external dependencies, so it can be copied to another machine (or a cluster login node's
shared folder) and opened by double-clicking.
"""
import pathlib
import re

root = pathlib.Path(__file__).resolve().parent.parent
html = (root / 'index.html').read_text(encoding='utf-8')

# The MIT licence asks for its notice in every copy, and this file is meant to be passed around on its own.
doctype = '<!doctype html>'
assert html.startswith(doctype), 'index.html must start with ' + doctype
notice = (root / 'LICENSE').read_text(encoding='utf-8').strip()
html = doctype + '\n<!--\n' + notice + '\n-->' + html[len(doctype):]

html = re.sub(r'<link rel="stylesheet" href="([^"]+)">',
              lambda m: '<style>\n' + (root / m.group(1)).read_text(encoding='utf-8') + '\n</style>', html)
html = re.sub(r'<script src="([^"]+)"></script>',
              lambda m: '<script>\n' + (root / m.group(1)).read_text(encoding='utf-8').replace('</script', '<\\/script') + '\n</script>', html)

out = root / 'dist' / 'tfsc_viewer.html'
out.parent.mkdir(exist_ok=True)
out.write_text(html, encoding='utf-8')
print('wrote %s (%.0f KB)' % (out, out.stat().st_size / 1024))
