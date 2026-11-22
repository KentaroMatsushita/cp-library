const search = document.querySelector('#search');
const documented = document.querySelector('#documented');

function filterEntries() {
  const query = search.value.trim().toLocaleLowerCase();
  let visible = 0;
  document.querySelectorAll('.entry').forEach(entry => {
    entry.hidden = !entry.dataset.search.includes(query) ||
      (documented.checked && entry.dataset.documented !== '1');
    if (!entry.hidden) visible++;
  });
  document.querySelectorAll('.group').forEach(group => {
    group.hidden = ![...group.querySelectorAll('.entry')].some(entry => !entry.hidden);
  });
  document.querySelector('#empty').hidden = visible > 0;
}
if (search) {
  search.addEventListener('input', filterEntries);
  documented.addEventListener('change', filterEntries);
}

const rawCode = new WeakMap();
const keywords = new Set(('alignas alignof asm auto bool break case catch char char16_t ' +
  'char32_t class const constexpr const_cast continue decltype default delete do double ' +
  'dynamic_cast else enum explicit export extern false float for friend goto if inline ' +
  'int long mutable namespace new noexcept nullptr operator private protected public ' +
  'register reinterpret_cast return short signed sizeof static static_assert static_cast ' +
  'struct switch template this thread_local throw true try typedef typeid typename union ' +
  'unsigned using virtual void volatile wchar_t while').split(' '));

function escapeHTML(text) {
  return text.replace(/[&<>"']/g, char => ({
    '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'
  })[char]);
}

function renderCode(element, source) {
  rawCode.set(element, source);
  // Tokenize before producing HTML; source text is never interpreted as markup.
  const tokens = /\/\*[\s\S]*?(?:\*\/|$)|\/\/[^\n]*|(?:u8|[LuU])?R"([^()\s\\]{0,16})\([\s\S]*?\)\1"|(?:u8|[LuU])?"(?:\\[\s\S]|[^"\\])*"|'(?:\\[\s\S]|[^'\\\n])*'|\b[A-Za-z_]\w*\b|\b(?:0[xX][\da-fA-F']+|\d[\w'.]*(?:[+-]\d[\w']*)?)/g;
  const lines = [''];
  function append(text, style = '') {
    text.split('\n').forEach((part, index) => {
      if (index) lines.push('');
      lines[lines.length - 1] += style && part
        ? `<span class="tok-${style}">${escapeHTML(part)}</span>` : escapeHTML(part);
    });
  }
  let position = 0;
  for (const match of source.matchAll(tokens)) {
    append(source.slice(position, match.index));
    const token = match[0];
    const style = token.startsWith('//') || token.startsWith('/*') ? 'comment' :
      /^(?:(?:u8|[LuU])?R?"|')/.test(token) ? 'string' :
      /^\d/.test(token) ? 'number' : keywords.has(token) ? 'keyword' : '';
    append(token, style);
    position = match.index + token.length;
  }
  append(source.slice(position));
  const finalNewline = source.endsWith('\n');
  if (finalNewline) lines.pop();
  element.innerHTML = lines.map((line, index) =>
    `<span class="code-line" data-line="${index + 1}"${element.id ? ` id="${element.id}-L${index + 1}"` : ''}>${line}</span>`
  ).join('\n') + (finalNewline ? '\n' : '');
  element.classList.add('highlighted');
}
document.querySelectorAll('pre code').forEach(element => renderCode(element, element.textContent));

async function copyText(text) {
  try {
    await navigator.clipboard.writeText(text);
  } catch {
    const input = document.createElement('textarea');
    input.value = text;
    input.className = 'clipboard-fallback';
    document.body.append(input);
    input.select();
    const copied = document.execCommand('copy');
    input.remove();
    if (!copied) throw new Error('Copy unavailable');
  }
}
document.querySelectorAll('[data-copy], [data-copy-text]').forEach(button => {
  const label = button.textContent;
  button.addEventListener('click', async () => {
    const target = document.getElementById(button.dataset.copy);
    try {
      await copyText(button.dataset.copyText ?? rawCode.get(target) ?? target.textContent);
      button.textContent = 'Copied';
      setTimeout(() => { button.textContent = label; }, 1800);
    } catch {
      button.textContent = 'コピーできませんでした';
      if (target) {
        const range = document.createRange();
        range.selectNodeContents(target);
        const selection = window.getSelection();
        selection.removeAllRanges();
        selection.addRange(range);
      }
    }
  });
});

document.querySelectorAll('[data-code-viewer]').forEach(viewer => {
  const element = viewer.querySelector('code');
  const initialMode = viewer.dataset.initialMode || 'source';
  const code = { [initialMode]: rawCode.get(element) };
  const tabs = [...viewer.querySelectorAll('[data-code-mode]')];
  const download = viewer.querySelector('[data-download]');
  const message = viewer.querySelector('[role="status"]');
  let request = 0;
  tabs.forEach(tab => {
    tab.addEventListener('click', async () => {
      const currentRequest = ++request;
      const mode = tab.dataset.codeMode;
      const bundled = mode === 'bundle';
      const label = bundled ? 'Bundle' : 'Code';
      message.textContent = code[mode] === undefined ? `${label} を読み込み中…` : '';
      try {
        if (code[mode] === undefined) {
          const response = await fetch(viewer.dataset[mode]);
          if (!response.ok) throw new Error(`HTTP ${response.status}`);
          code[mode] = await response.text();
        }
        if (currentRequest !== request) return;
        renderCode(element, code[mode]);
        tabs.forEach(button => button.setAttribute('aria-pressed', String(button === tab)));
        download.href = viewer.dataset[mode];
        message.textContent = bundled
          ? '標準ヘッダを読み込んだテンプレートの後ろに貼り付けてください。' : '';
      } catch {
        if (currentRequest === request) message.textContent = `読み込めませんでした。もう一度 ${label} を選んでください。`;
      }
    });
  });
});
