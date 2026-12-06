(() => {
  'use strict';

  // Python has already parsed directives and preserved comments/line markers.
  // This executor only expands those recipes and merges branch-local seen sets.
  function compile(data, selected, keep = true) {
    if (data.version !== 1 || !data.files) throw new Error('Unsupported bundle data');
    if (!Array.isArray(selected) || !selected.length) throw new Error('bundle_many needs at least one published path');
    const files = new Map(Object.entries(data.files));
    const entries = new Set(selected), dependencies = new Set(), unresolved = new Set(), includes = new Set();
    const active = [];
    let definite = new Set(), possible = new Set();
    function expand(path) {
      const recipe = files.get(path);
      if (!recipe) throw new Error('Not a published source: ' + path);
      if (active.includes(path)) {
        if (recipe.once || recipe.guarded) return '';
        throw new Error('Unguarded include cycle: ' + [...active, path].join(' -> '));
      }
      if (recipe.once) {
        if (definite.has(path)) return '';
        if (possible.has(path) && !recipe.guarded)
          throw new Error('Conditional pragma-once dependency may be repeated: ' + path +
            '; use a source include guard or an unconditional dependency include');
        definite.add(path);
        possible.add(path);
      }
      active.push(path);
      const output = [`#line 1 "${path}"\n`], frames = [];
      let activeBranch = true;
      for (const part of recipe.parts) {
        if (typeof part === 'string') { output.push(part); continue; }
        const kind = part.kind;
        if (kind === 'if' || kind === 'ifdef' || kind === 'ifndef') {
          frames.push({before: [new Set(definite), new Set(possible)], parent: activeBranch,
            remaining: activeBranch && part.truth !== true, outcomes: [], hadElse: false});
          activeBranch = activeBranch && part.truth !== false;
        } else if (kind === 'elif' || kind === 'else' || kind === 'endif') {
          if (!frames.length) throw new Error(`Unmatched #${kind}: ${path}:${part.line}`);
          const frame = frames[frames.length - 1];
          if (activeBranch) frame.outcomes.push([new Set(definite), new Set(possible)]);
          definite = new Set(frame.before[0]);
          possible = new Set(frame.before[1]);
          if (kind === 'endif') {
            if (frame.parent && frame.remaining) frame.outcomes.push(frame.before);
            if (frame.outcomes.length) {
              definite = new Set(frame.outcomes[0][0]);
              possible = new Set();
              for (const [certain, maybe] of frame.outcomes) {
                for (const seen of definite) if (!certain.has(seen)) definite.delete(seen);
                for (const seen of maybe) possible.add(seen);
              }
            }
            frames.pop();
            activeBranch = frame.parent;
          } else {
            if (frame.hadElse) throw new Error(`Unexpected #${kind} after #else: ${path}:${part.line}`);
            if (kind === 'else') {
              activeBranch = frame.parent && frame.remaining;
              frame.remaining = false;
              frame.hadElse = true;
            } else {
              activeBranch = frame.parent && frame.remaining && part.truth !== false;
              if (part.truth === true) frame.remaining = false;
            }
          }
        } else if (kind === 'local') {
          dependencies.add(part.path);
          output.push(...(activeBranch ? [part.before, expand(part.path), part.after] : [part.inactive]));
          continue;
        } else if (kind === 'external') {
          includes.add(part.include);
          if (part.unresolved) unresolved.add(part.unresolved);
          output.push(keep ? part.text : part.without);
          continue;
        } else throw new Error('Unknown bundle instruction: ' + kind);
        output.push(part.text);
      }
      if (frames.length) throw new Error('Unclosed conditional directive: ' + path);
      active.pop();
      return output.join('');
    }
    const code = (keep ? '' : '// Read the required standard headers before this bundle.\n') + selected.map(expand).join('');
    return {code, dependencies: [...dependencies].filter(path => !entries.has(path)),
      unresolved: [...unresolved], required_includes: [...includes]};
  }

  if (typeof module !== 'undefined' && module.exports) module.exports = {compile};
  if (typeof document === 'undefined') return;
  const root = document.querySelector('[data-bundle-builder]');
  if (!root) return;

  const search = document.getElementById('bundle-search');
  const fileList = document.getElementById('bundle-files');
  const selectedList = document.getElementById('bundle-selected');
  const copy = document.getElementById('bundle-copy');
  const download = document.getElementById('bundle-download');
  const clear = document.getElementById('bundle-clear');
  const preset = document.getElementById('bundle-preset');
  const includeHeaders = document.getElementById('bundle-includes');
  const message = document.getElementById('bundle-message');
  const code = document.getElementById('combined-source');
  const summary = document.getElementById('bundle-summary');
  const required = document.getElementById('bundle-required');
  const requiredCode = document.getElementById('bundle-required-code');
  const defaults = ['geometry/float/base.hpp', 'geometry/float/directed_line_enumeration.hpp'];
  const parameters = new URL(location.href).searchParams;
  let selected = parameters.has('file') ? parameters.getAll('file').filter(Boolean) : defaults.slice();
  let data, objectURL;
  const entries = new Map(), rows = new Map();
  includeHeaders.checked = parameters.get('includes') !== '0';

  function normalize() {
    selected = [...new Set(selected)];
    if (selected.includes('my_template.hpp'))
      selected = ['my_template.hpp', ...selected.filter(path => path !== 'my_template.hpp')];
  }
  function updateURL() {
    const url = new URL(location.href);
    url.searchParams.delete('file');
    for (const path of selected.length ? selected : ['']) url.searchParams.append('file', path);
    if (includeHeaders.checked) url.searchParams.delete('includes');
    else url.searchParams.set('includes', '0');
    try { history.replaceState(null, '', url.href); } catch { /* Selection still works if history is unavailable. */ }
  }
  function resetOutput() {
    copy.disabled = true;
    copy.textContent = 'Copy';
    download.removeAttribute('href');
    download.setAttribute('aria-disabled', 'true');
    if (objectURL) URL.revokeObjectURL(objectURL);
    objectURL = undefined;
    renderCode(code, '');
    summary.textContent = `${selected.length} ファイルを選択`;
    if (required) required.hidden = true;
  }
  function renderSelected() {
    selectedList.replaceChildren();
    const chosen = new Set(selected);
    for (const [path, row] of rows) row.input.checked = chosen.has(path);
    for (const path of selected) {
      const item = document.createElement('li');
      const name = document.createElement('code');
      name.textContent = path;
      const remove = document.createElement('button');
      remove.type = 'button';
      remove.className = 'bundle-remove';
      remove.textContent = '削除';
      remove.setAttribute('aria-label', `${path} を選択から外す`);
      remove.addEventListener('click', () => { selected = selected.filter(value => value !== path); update(); });
      item.append(name, remove);
      selectedList.append(item);
    }
    clear.disabled = !selected.length;
  }
  function update() {
    normalize();
    updateURL();
    renderSelected();
    resetOutput();
    if (!data) return;
    if (!selected.length) { message.textContent = 'ライブラリを選択してください。'; return; }
    try {
      const unknown = selected.find(path => !entries.has(path));
      if (unknown) throw new Error('見つからないファイル: ' + unknown);
      const result = compile(data, selected, includeHeaders.checked);
      renderCode(code, result.code);
      objectURL = URL.createObjectURL(new Blob([result.code], {type: 'text/plain;charset=utf-8'}));
      download.href = objectURL;
      download.setAttribute('aria-disabled', 'false');
      copy.disabled = false;
      const lines = result.code.split('\n').length - Number(result.code.endsWith('\n'));
      summary.textContent = `選択 ${selected.length} ファイル・依存 ${result.dependencies.length} ファイル・${lines.toLocaleString()} 行`;
      message.textContent = result.unresolved.length
        ? '別途用意が必要な依存: ' + result.unresolved.join(', ') : '';
      if (required && requiredCode) {
        required.hidden = includeHeaders.checked || !result.required_includes.length;
        requiredCode.textContent = result.required_includes.join('\n');
      }
    } catch (error) {
      resetOutput();
      message.textContent = 'コードを生成できませんでした。' + error.message;
    }
  }
  function filter() {
    const terms = search.value.trim().toLocaleLowerCase().split(/\s+/).filter(Boolean);
    let visible = 0;
    for (const row of rows.values()) {
      row.element.hidden = !terms.every(term => row.search.includes(term));
      if (!row.element.hidden) ++visible;
    }
    empty.hidden = visible > 0;
  }
  const empty = document.createElement('li');
  empty.className = 'bundle-empty';
  empty.textContent = '該当するライブラリがありません。';
  search.addEventListener('input', filter);
  clear.addEventListener('click', () => { selected = []; update(); });
  preset.addEventListener('click', () => { selected = defaults.slice(); update(); });
  includeHeaders.addEventListener('change', update);
  window.addEventListener('beforeunload', () => { if (objectURL) URL.revokeObjectURL(objectURL); });
  normalize();
  updateURL();
  renderSelected();
  resetOutput();
  message.textContent = '読み込み中…';

  (async () => {
    try {
      const response = await fetch(root.dataset.index);
      if (!response.ok) throw new Error('HTTP ' + response.status);
      data = await response.json();
      if (data.version !== 1 || !Array.isArray(data.entries) || !data.files) throw new Error('Invalid bundle data');
      fileList.replaceChildren();
      const fragment = document.createDocumentFragment();
      for (const entry of data.entries) {
        entries.set(entry.path, entry);
        const item = document.createElement('li');
        item.className = 'bundle-file';
        const label = document.createElement('label');
        const input = document.createElement('input');
        input.type = 'checkbox';
        input.value = entry.path;
        const title = document.createElement('span');
        title.textContent = entry.title;
        const path = document.createElement('code');
        path.textContent = entry.path;
        label.append(input, title, path);
        item.append(label);
        fragment.append(item);
        rows.set(entry.path, {element: item, input, search: (entry.path + ' ' + entry.title).toLocaleLowerCase()});
        input.addEventListener('change', () => {
          selected = input.checked ? [...selected, entry.path] : selected.filter(path => path !== entry.path);
          update();
        });
      }
      fragment.append(empty);
      fileList.append(fragment);
      filter();
      update();
    } catch {
      data = undefined;
      resetOutput();
      message.textContent = '読み込めませんでした。ページを再読み込みしてください。';
    }
  })();
})();
