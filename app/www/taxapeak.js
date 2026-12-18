// TaxaPeak - the few lines of JavaScript the app needs.
(function () {
  // Buttons and menu entries that move to another page carry data-goto="page"
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-goto]');
    if (!el || !window.Shiny) return;
    e.preventDefault();
    Shiny.setInputValue('goto', el.getAttribute('data-goto'), { priority: 'event' });
  });

  // Buttons that open a file or folder on this computer carry data-open="path"
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-open]');
    if (!el || !window.Shiny) return;
    e.preventDefault();
    Shiny.setInputValue('open_path', el.getAttribute('data-open'), { priority: 'event' });
  });

  // Quiz answers: data-quiz="3" data-answer="2"
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-quiz]');
    if (!el || !window.Shiny) return;
    e.preventDefault();
    Shiny.setInputValue('quiz_answer',
      { quiz: parseInt(el.getAttribute('data-quiz'), 10), answer: parseInt(el.getAttribute('data-answer'), 10) },
      { priority: 'event' });
  });

  // "Traces" buttons in the list of samples to check: data-pick="S0003"
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-pick]');
    if (!el || !window.Shiny) return;
    e.preventDefault();
    Shiny.setInputValue('pick_sample', el.getAttribute('data-pick'), { priority: 'event' });
  });

  // The line under a dropdown of the reads table shows the whole name of the read it shows
  function choiceFileLine(sel) {
    if (!sel || sel.tagName !== 'SELECT') return;
    var opt = sel.options[sel.selectedIndex];
    var line = document.querySelector('[data-choice-file="' + sel.getAttribute('data-choice-row') + sel.getAttribute('data-choice-what') + '"]');
    var file = opt ? opt.getAttribute('data-file') || '' : '';
    if (line) line.textContent = file || (sel.getAttribute('data-choice-what') === 'F' ? 'no forward read' : 'no reverse read');
    sel.title = opt ? opt.textContent : '';
  }
  // Your own choice of reads (Files page): a dropdown or tick box sends {row, what, value}
  document.addEventListener('change', function (e) {
    var el = e.target.closest('[data-choice-row]');
    if (!el || !window.Shiny) return;
    choiceFileLine(el);
    var what = el.getAttribute('data-choice-what');
    Shiny.setInputValue('read_choice', {
      row: parseInt(el.getAttribute('data-choice-row'), 10), what: what,
      value: what === 'use' ? (el.checked ? 'yes' : 'no') : el.value
    }, { priority: 'event' });
  });
  // "Make pairs yourself": the ticked reads go to the server as a list of row numbers
  document.addEventListener('change', function (e) {
    var el = e.target.closest('input[data-pair-tick]');
    if (!el || !window.Shiny) return;
    var tr = el.closest('[data-pair-tr]');
    if (tr) tr.classList.toggle('ticked', el.checked);
    var ticks = [];
    document.querySelectorAll('input[data-pair-tick]:checked').forEach(function (b) { ticks.push(parseInt(b.getAttribute('data-pair-tick'), 10)); });
    Shiny.setInputValue('pair_ticks', ticks, { priority: 'event' });
  });
  function safeTone(t) { return String(t || '').replace(/[^a-z]/g, ''); }
  // Make pairs yourself: show or hide the reads you have already placed
  document.addEventListener('change', function (e) {
    if (!e.target || e.target.id !== 'pair_show_placed') return;
    var w = document.querySelector('.tp-pair-wrap');
    if (w) w.classList.toggle('show-placed', e.target.checked);
  });
  // Accept one suggested pair, or all of them
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-pair-accept]');
    if (!el || !window.Shiny) return;
    e.preventDefault();
    Shiny.setInputValue('pair_accept', el.getAttribute('data-pair-accept'), { priority: 'event' });
  });
  // How the file names were read: use TaxaPeak's reading for a folder (or all), or go back
  document.addEventListener('click', function (e) {
    var use = e.target.closest('[data-name-use]');
    var undo = e.target.closest('[data-name-undo]');
    if ((!use && !undo) || !window.Shiny) return;
    e.preventDefault();
    if (use) Shiny.setInputValue('name_reading', { what: 'use', k: use.getAttribute('data-name-use') }, { priority: 'event' });
    else Shiny.setInputValue('name_reading', { what: 'undo', k: '' }, { priority: 'event' });
  });
  // Rename a pair you made: the name field opens in its row
  function renameBox(row) { return document.querySelector('[data-rename-box="' + row + '"]'); }
  function renameSend(row) {
    var input = document.querySelector('[data-rename-input="' + row + '"]');
    if (input && window.Shiny) Shiny.setInputValue('choice_rename', { row: parseInt(row, 10), name: input.value }, { priority: 'event' });
  }
  document.addEventListener('click', function (e) {
    var open = e.target.closest('[data-choice-rename]');
    if (open) {
      var b = renameBox(open.getAttribute('data-choice-rename'));
      if (b) { b.hidden = false; var i = b.querySelector('input'); if (i) { i.focus(); i.select(); } }
      return;
    }
    var save = e.target.closest('[data-rename-save]');
    if (save) { renameSend(save.getAttribute('data-rename-save')); return; }
    var cancel = e.target.closest('[data-rename-cancel]');
    if (cancel) { var c = renameBox(cancel.getAttribute('data-rename-cancel')); if (c) c.hidden = true; }
  });
  document.addEventListener('keydown', function (e) {
    var input = e.target && e.target.closest ? e.target.closest('[data-rename-input]') : null;
    if (!input) return;
    if (e.key === 'Enter') { e.preventDefault(); renameSend(input.getAttribute('data-rename-input')); }
    if (e.key === 'Escape') { var b = renameBox(input.getAttribute('data-rename-input')); if (b) b.hidden = true; }
  });
  // "Delete" of a pair you made, in the table of samples
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-choice-remove]');
    if (!el || !window.Shiny) return;
    e.preventDefault();
    Shiny.setInputValue('choice_remove', parseInt(el.getAttribute('data-choice-remove'), 10), { priority: 'event' });
  });
  document.addEventListener('input', function (e) {
    if (!e.target || e.target.id !== 'pair_find') return;
    var q = e.target.value.trim().toLowerCase();
    document.querySelectorAll('[data-pair-tr]').forEach(function (tr) {
      tr.style.display = !q || (tr.getAttribute('data-find') || '').indexOf(q) >= 0 ? '' : 'none';
    });
  });
  // ... and the search box above the table of samples shows only the samples that match
  document.addEventListener('input', function (e) {
    if (!e.target || e.target.id !== 'choice_find') return;
    var q = e.target.value.trim().toLowerCase();
    var number = /^[0-9]+$/.test(q);          // "15" finds sample 15, not every folder with 15 in its date
    document.querySelectorAll('[data-choice-tr]').forEach(function (tr) {
      var hit = !q || (number ? tr.getAttribute('data-id') === q || tr.getAttribute('data-id') === q.replace(/^0+(?=[0-9])/, '')
                              : (tr.getAttribute('data-find') || '').indexOf(q) >= 0);
      tr.style.display = hit ? '' : 'none';
    });
  });

  function whenShiny(fn) {
    if (window.Shiny && Shiny.addCustomMessageHandler) fn();
    else onShinyEvent('shiny:connected', fn, true);
  }

  // Shiny sends its events through jQuery, which plain addEventListener does not hear
  function onShinyEvent(name, fn, once) {
    if (window.jQuery) { if (once) jQuery(document).one(name, fn); else jQuery(document).on(name, fn); }
    else document.addEventListener(name, fn, once ? { once: true } : false);
  }

  whenShiny(function () {
    // The server tells us which page is showing and which steps are done
    Shiny.addCustomMessageHandler('tp-page', function (msg) {
      document.querySelectorAll('.tp-nav [data-goto]').forEach(function (a) {
        a.classList.toggle('active', a.getAttribute('data-goto') === msg.page);
        var done = (msg.done || []).indexOf(a.getAttribute('data-goto')) >= 0;
        a.classList.toggle('done', done);
      });
      var main = document.querySelector('.tp-main');
      if (main && msg.scroll !== false) main.scrollTo({ top: 0 });
      window.scrollTo({ top: 0 });
    });
    // The server checked a change of the choice of reads: show the state of every row again,
    // and where every read is now used ("Make pairs yourself"); reads you placed are hidden there
    Shiny.addCustomMessageHandler('tp-choice-rows', function (info) {
      (info.rows || []).forEach(function (msg) {
        var tr = document.querySelector('[data-choice-tr="' + msg.row + '"]');
        if (!tr) return;
        tr.classList.toggle('off', !msg.use);
        tr.querySelectorAll('select[data-choice-row]').forEach(function (s) {
          var f = s.getAttribute('data-choice-what') === 'F';
          s.disabled = !msg.use;
          s.classList.toggle('changed', f ? msg.changedF : msg.changedR);
          var auto = s.querySelector('option[value="auto"]');
          if (auto) {
            auto.textContent = f ? msg.autoF : msg.autoR;
            auto.title = auto.textContent;
            auto.setAttribute('data-file', (f ? msg.autoFileF : msg.autoFileR) || '');
          }
          choiceFileLine(s);
        });
        var box = tr.querySelector('input[data-choice-what="use"]');
        if (box) box.checked = !!msg.use;
        var pill = tr.querySelector('[data-choice-state]');
        if (pill) { pill.textContent = msg.text; pill.className = 'tp-pill ' + safeTone(msg.tone); }
        var ck = tr.querySelector('[data-choice-check]');
        if (ck) { ck.textContent = msg.check || ''; ck.className = 'tp-check ' + safeTone(msg.checkTone); }
      });
      (info.where || []).forEach(function (w) {
        var el = document.querySelector('[data-pair-where="' + w.i + '"]');
        if (el) el.textContent = w.text;
        var tr = document.querySelector('[data-pair-tr="' + w.i + '"]');
        if (tr) tr.classList.toggle('placed', !!w.placed);
      });
      var n = document.getElementById('pair_placed_n');
      if (n && info.placed_n !== undefined) n.textContent = info.placed_n;
    });
    // A new name for a pair was refused: say why under the name field
    Shiny.addCustomMessageHandler('tp-rename-error', function (msg) {
      var el = document.querySelector('[data-rename-msg="' + msg.row + '"]');
      if (el) el.textContent = msg.text;
    });
    // A pair was made: untick everything
    Shiny.addCustomMessageHandler('tp-pair-clear', function (msg) {
      document.querySelectorAll('input[data-pair-tick]').forEach(function (b) { b.checked = false; });
      document.querySelectorAll('[data-pair-tr].ticked').forEach(function (tr) { tr.classList.remove('ticked'); });
      Shiny.setInputValue('pair_ticks', [], { priority: 'event' });
    });
    // Keep the newest line of the run log in view
    Shiny.addCustomMessageHandler('tp-log', function (msg) {
      var el = document.getElementById('run_log');
      if (el) el.scrollTop = el.scrollHeight;
    });
  });

  // ---- Tree page: your names, colours and groups ----------------------------------------------
  // Every change goes to the server as {what, row(s), key, value}; the server checks it.
  function styleSend(msg) { if (window.Shiny) Shiny.setInputValue('tree_style', msg, { priority: 'event' }); }
  document.addEventListener('change', function (e) {
    var t = e.target;
    if (!t || !t.getAttribute) return;
    if (t.hasAttribute('data-style-name')) styleSend({ what: 'name', row: t.getAttribute('data-style-name'), value: t.value });
    else if (t.hasAttribute('data-style-group')) styleSend({ what: 'group', row: t.getAttribute('data-style-group'), key: t.value });
    else if (t.hasAttribute('data-style-colour')) styleSend({ what: 'colour', key: t.getAttribute('data-style-colour'), value: t.value });
    else if (t.hasAttribute('data-style-gname')) styleSend({ what: 'gname', key: t.getAttribute('data-style-gname'), value: t.value });
    else if (t.hasAttribute('data-style-opt')) styleSend({ what: 'opt', key: t.getAttribute('data-style-opt'), value: t.checked });
    else if (t.hasAttribute('data-style-tickall')) {
      document.querySelectorAll('input[data-style-tick]').forEach(function (b) { b.checked = t.checked; });
    }
  });
  document.addEventListener('click', function (e) {
    var el = e.target.closest ? e.target.closest('[data-style-gadd], [data-style-gdel], [data-style-bulk], [data-style-pattern], [data-style-reset]') : null;
    if (!el) return;
    e.preventDefault();
    if (el.hasAttribute('data-style-gadd')) {
      var nm = document.querySelector('[data-style-newname]');
      if (nm && nm.value.trim()) styleSend({ what: 'gadd', value: nm.value });
    } else if (el.hasAttribute('data-style-gdel')) styleSend({ what: 'gdel', key: el.getAttribute('data-style-gdel') });
    else if (el.hasAttribute('data-style-bulk')) {
      var rows = [];
      document.querySelectorAll('input[data-style-tick]:checked').forEach(function (b) { rows.push(parseInt(b.getAttribute('data-style-tick'), 10)); });
      var g = document.querySelector('[data-style-bulk-group]');
      if (rows.length && g) styleSend({ what: 'bulk', rows: rows, key: g.value });
    } else if (el.hasAttribute('data-style-pattern')) {
      var p = document.querySelector('[data-style-pattern-sel]');
      if (p) styleSend({ what: 'pattern', value: p.value });
    } else if (el.hasAttribute('data-style-reset')) styleSend({ what: 'reset' });
  });
  // Enter in a name field: done (the change is sent); in the field for a new group: add it
  document.addEventListener('keydown', function (e) {
    var t = e.target;
    if (e.key !== 'Enter' || !t || !t.getAttribute) return;
    if (t.hasAttribute('data-style-name') || t.hasAttribute('data-style-gname')) { e.preventDefault(); t.blur(); }
    else if (t.hasAttribute('data-style-newname')) {
      e.preventDefault();
      if (t.value.trim()) styleSend({ what: 'gadd', value: t.value });
    }
  });

  // ---- Traces on "Your numbers" (step 2) ---------------------------------------------------
  // The server sends the reads of one sample (tp-traces) and where the trimming numbers cut
  // them (tp-trace-cuts). Each read gets a strip with the quality of every base and a
  // detailed trace that can be moved along the read. Nothing is sent back to the server.
  var TR = { key: null, reads: [], cuts: null, views: [], observing: false };
  var TR_COL = { A: '#1F9D55', C: '#2F6FE0', G: '#2B2D42', T: '#E63946' };
  var TR_PX = 1.2;                         // pixels per trace point in the detailed trace
  var TR_OVER_H = 66, TR_DET_H = 206;      // heights of the strip and of the trace
  var TR_OVER_L = 30, TR_OVER_R = 6;       // margins of the strip

  function trColor(b) { return TR_COL[b] || '#9A9AA8'; }
  function trNum(x) { return String(x).replace(/\B(?=(\d{3})+(?!\d))/g, ','); }
  function trEl(tag, cls, text) {
    var el = document.createElement(tag);
    if (cls) el.className = cls;
    if (text !== undefined) el.textContent = text;
    return el;
  }
  // a canvas sharp on every screen; null while it is not shown
  function trPrep(c, h) {
    var w = c.clientWidth;
    if (!w) return null;
    var dpr = window.devicePixelRatio || 1, W = Math.round(w * dpr), H = Math.round(h * dpr);
    if (c.width !== W) c.width = W;
    if (c.height !== H) c.height = H;
    var ctx = c.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return { ctx: ctx, w: w, h: h };
  }
  // the trace position of base i (counted from 1); past the last peak the spacing goes on
  function trScan(r, i) {
    var p = r.ploc, m = p.length;
    if (!m) return 0;
    if (i >= 1 && i <= m) return p[i - 1];
    var sp = m > 1 ? (p[m - 1] - p[0]) / (m - 1) : 12;
    return i < 1 ? p[0] - (1 - i) * sp : p[m - 1] + (i - m) * sp;
  }
  // the position between base k and base k + 1: where a cut is drawn
  function trEdge(r, k) { return (trScan(r, k) + trScan(r, k + 1)) / 2; }
  // the base nearest to a trace position
  function trBaseAt(r, s) {
    var p = r.ploc, lo = 0, hi = p.length - 1;
    if (hi < 0) return 1;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (p[mid] < s) lo = mid + 1; else hi = mid; }
    if (lo > 0 && Math.abs(p[lo - 1] - s) < Math.abs(p[lo] - s)) lo--;
    return lo + 1;
  }
  function trInfo(i) {
    var c = TR.cuts;
    if (!c || c.key !== TR.key || !c.reads) return null;
    for (var k = 0; k < c.reads.length; k++) if (c.reads[k].i === i) return c.reads[k];
    return null;
  }
  function trCut(i, which) { var x = trInfo(i); return x ? x[which] || null : null; }
  function trKept(c) { return c && c.start !== null && c.start !== undefined; }

  // the detailed trace: which part is shown
  function trVisible(v) { return Math.max(50, (v.det.clientWidth - 12) / TR_PX); }
  function trClamp(v) {
    var r = v.r, vis = trVisible(v);
    var lo = r.x0 - 30, hi = r.x0 + r.A.length * r.step - vis + 30;
    if (hi < lo) hi = lo;
    v.s0 = Math.min(hi, Math.max(lo, v.s0));
  }
  function trCenter(v, scan, frac) { v.s0 = scan - trVisible(v) * (frac === undefined ? 0.5 : frac); trClamp(v); }
  // at first the trace shows the start of the read and your first cut
  function trStart(v) {
    var c = trCut(v.r.i, 'yours');
    if (trKept(c)) trCenter(v, trEdge(v.r, c.start - 1), 0.35);
    else { v.s0 = v.r.x0 - 30; trClamp(v); }
  }

  function trGrey(ctx, a, b, h) {
    if (b <= a) return;
    ctx.save();
    ctx.beginPath(); ctx.rect(a, 0, b - a, h); ctx.clip();
    ctx.fillStyle = '#EEE9E2'; ctx.fillRect(a, 0, b - a, h);
    ctx.strokeStyle = 'rgba(150, 138, 124, 0.22)'; ctx.lineWidth = 1;
    ctx.beginPath();
    for (var x = a - h; x < b; x += 9) { ctx.moveTo(x, h); ctx.lineTo(x + h, 0); }
    ctx.stroke();
    ctx.restore();
  }
  function trLine(ctx, x, y0, y1, color, dash) {
    x = Math.round(x) + 0.5;
    ctx.strokeStyle = color; ctx.lineWidth = dash ? 1.5 : 2; ctx.setLineDash(dash || []);
    ctx.beginPath(); ctx.moveTo(x, y0); ctx.lineTo(x, y1); ctx.stroke();
    ctx.setLineDash([]);
  }
  function trTag(ctx, x, y, text, right) {
    ctx.font = '600 10.5px system-ui, sans-serif';
    var w = ctx.measureText(text).width + 8, x0 = right ? x + 4 : x - 4 - w;
    ctx.fillStyle = 'rgba(255, 255, 255, 0.92)'; ctx.fillRect(x0, y - 11, w, 15);
    ctx.fillStyle = '#2B2D42'; ctx.textAlign = 'left'; ctx.fillText(text, x0 + 4, y);
  }

  function trDrawDetail(v) {
    var r = v.r, g = trPrep(v.det, TR_DET_H);
    if (!g) return;
    if (v.s0 === null) trStart(v);
    trClamp(v);
    var ctx = g.ctx, w = g.w, h = g.h, padL = 6, padR = 6;
    var yNum = 11, yBase = 27, top = 36, base = h - 46, qTop = h - 40, qBot = h - 5;
    var s0 = v.s0, s1 = s0 + (w - padL - padR) / TR_PX;
    var X = function (s) { return padL + (s - s0) * TR_PX; };
    var cut = trCut(r.i, 'yours'), rec = trCut(r.i, 'rec');
    ctx.save();
    ctx.beginPath(); ctx.rect(padL, 0, w - padL - padR, h); ctx.clip();
    // grey: what your numbers cut away
    if (cut) {
      if (!trKept(cut)) trGrey(ctx, padL, w - padR, h);
      else {
        trGrey(ctx, padL, Math.min(w - padR, X(trEdge(r, cut.start - 1))), h);
        trGrey(ctx, Math.max(padL, X(trEdge(r, cut.end))), w - padR, h);
      }
    }
    // the four dyes, scaled to the highest peak in view
    var k0 = Math.max(0, Math.floor((s0 - r.x0) / r.step) - 1);
    var k1 = Math.min(r.A.length - 1, Math.ceil((s1 - r.x0) / r.step) + 1);
    var mx = 0;
    ['A', 'C', 'G', 'T'].forEach(function (b) { var a = r[b]; for (var k = k0; k <= k1; k++) if (a[k] > mx) mx = a[k]; });
    mx = Math.max(mx * 1.05, r.gmax * 0.03, 1);
    var hh = base - top;
    ctx.lineWidth = 1.25; ctx.lineJoin = 'round';
    ['G', 'A', 'T', 'C'].forEach(function (b) {
      var a = r[b];
      ctx.strokeStyle = trColor(b);
      ctx.beginPath();
      for (var k = k0; k <= k1; k++) {
        var x = X(r.x0 + k * r.step), y = base - Math.min(1, a[k] / mx) * hh;
        if (k === k0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.stroke();
    });
    ctx.strokeStyle = '#E2D8CA'; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(padL, base + 0.5); ctx.lineTo(w - padR, base + 0.5); ctx.stroke();
    // the base calls, every 10th position, and the quality of each base (dotted: Q20)
    var qy = function (q) { return qBot - Math.min(q, 60) / 60 * (qBot - qTop); };
    ctx.setLineDash([2, 3]);
    ctx.beginPath(); ctx.moveTo(padL, Math.round(qy(20)) + 0.5); ctx.lineTo(w - padR, Math.round(qy(20)) + 0.5); ctx.stroke();
    ctx.setLineDash([]);
    ctx.textAlign = 'center';
    var i0 = Math.max(1, trBaseAt(r, s0) - 1), i1 = Math.min(r.ploc.length, trBaseAt(r, s1) + 1);
    for (var i = i0; i <= i1; i++) {
      var x = X(r.ploc[i - 1]);
      if (x < padL - 8 || x > w - padR + 8) continue;
      var ch = r.bases.charAt(i - 1);
      ctx.font = '700 12px ui-monospace, Consolas, Menlo, monospace';
      ctx.fillStyle = trColor(ch); ctx.fillText(ch, x, yBase);
      var q = r.qv[i - 1] || 0, y = qy(q);
      ctx.fillStyle = q >= 30 ? '#7DBFB4' : q >= 20 ? '#B3DAD3' : q >= 10 ? '#F1C48D' : '#F0A6AE';
      ctx.fillRect(x - 3, y, 6, qBot - y);
      if (i % 10 === 0) { ctx.font = '10px system-ui, sans-serif'; ctx.fillStyle = '#8A8FA0'; ctx.fillText(trNum(i), x, yNum); }
    }
    // the cuts: dashed = the recommended numbers, solid = yours
    if (trKept(rec)) {
      trLine(ctx, X(trEdge(r, rec.start - 1)), 0, h, '#D97B28', [6, 4]);
      trLine(ctx, X(trEdge(r, rec.end)), 0, h, '#D97B28', [6, 4]);
    }
    if (trKept(cut)) {
      var a = X(trEdge(r, cut.start - 1)), b = X(trEdge(r, cut.end));
      trLine(ctx, a, 0, h, '#2B2D42'); trLine(ctx, b, 0, h, '#2B2D42');
      if (a > padL && a < w - padR) trTag(ctx, a, top + 10, 'kept from base ' + cut.start, true);
      if (b > padL && b < w - padR) trTag(ctx, b, top + 10, 'kept to base ' + cut.end, false);
    }
    ctx.restore();
  }

  function trDrawOver(v) {
    var r = v.r, g = trPrep(v.over, TR_OVER_H);
    if (!g) return;
    var ctx = g.ctx, w = g.w, h = g.h, top = 5, bot = h - 14, n = r.n;
    var bw = (w - TR_OVER_L - TR_OVER_R) / Math.max(1, n);
    var X = function (i) { return TR_OVER_L + (i - 1) * bw; };     // left edge of base i
    var Y = function (q) { return bot - Math.min(q, 60) / 60 * (bot - top); };
    var cut = trCut(r.i, 'yours'), rec = trCut(r.i, 'rec');
    var nums = TR.cuts && TR.cuts.key === TR.key ? TR.cuts.yours : null;
    for (var i = 1; i <= n; i++) {
      var q = r.qv[i - 1] || 0, kept = trKept(cut) && i >= cut.start && i <= cut.end;
      ctx.fillStyle = !cut ? '#B3DAD3' : !kept ? '#DDD6CD' : q >= 20 ? '#5FB3A6' : q >= 10 ? '#EDB46F' : '#EC8E98';
      var y = Y(q);
      ctx.fillRect(X(i), y, Math.max(1, bw - (bw > 3 ? 0.6 : 0)), bot - y);
    }
    if (nums) {
      // the average quality over your window, and the quality it must reach
      var win = Math.max(1, nums.win), thr = nums.qv;
      if (n >= win) {
        ctx.strokeStyle = 'rgba(43, 45, 66, 0.8)'; ctx.lineWidth = 1.2;
        ctx.beginPath();
        var sum = 0;
        for (var j = 0; j < win; j++) sum += r.qv[j] || 0;
        for (var s = 1; s + win - 1 <= n; s++) {
          if (s > 1) sum += (r.qv[s + win - 2] || 0) - (r.qv[s - 2] || 0);
          var mxp = X(s) + win * bw / 2, my = Y(sum / win);
          if (s === 1) ctx.moveTo(mxp, my); else ctx.lineTo(mxp, my);
        }
        ctx.stroke();
      }
      var ty = Math.round(Y(thr)) + 0.5;
      ctx.strokeStyle = '#2B2D42'; ctx.lineWidth = 1; ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(TR_OVER_L, ty); ctx.lineTo(w - TR_OVER_R, ty); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = '#2B2D42'; ctx.font = '700 10px system-ui, sans-serif'; ctx.textAlign = 'right';
      ctx.fillText('Q' + thr, TR_OVER_L - 4, ty + 3);
    }
    if (trKept(rec)) { trLine(ctx, X(rec.start), 0, bot, '#D97B28', [4, 3]); trLine(ctx, X(rec.end + 1), 0, bot, '#D97B28', [4, 3]); }
    if (trKept(cut)) { trLine(ctx, X(cut.start), 0, bot, '#2B2D42'); trLine(ctx, X(cut.end + 1), 0, bot, '#2B2D42'); }
    // the part shown in the detailed trace below
    if (v.det && v.det.clientWidth && v.s0 !== null && r.ploc && r.ploc.length) {
      var b0 = trBaseAt(r, v.s0), b1 = trBaseAt(r, v.s0 + trVisible(v));
      var x0 = X(b0), x1 = X(b1 + 1);
      ctx.fillStyle = 'rgba(47, 111, 224, 0.10)'; ctx.fillRect(x0, 1, x1 - x0, bot - 1);
      ctx.strokeStyle = '#2F6FE0'; ctx.lineWidth = 1.5; ctx.strokeRect(Math.round(x0) + 0.5, 1.5, Math.max(2, Math.round(x1 - x0)), bot - 2);
    }
    ctx.fillStyle = '#8A8FA0'; ctx.font = '10px system-ui, sans-serif'; ctx.textAlign = 'center';
    var every = n > 1600 ? 200 : 100;
    for (var t = every; t < n; t += every) ctx.fillText(trNum(t), X(t) + bw / 2, h - 3);
  }

  function trHead(v) {
    var r = v.r, info = trInfo(r.i);
    if (!info) { v.keep.textContent = ''; v.rec.textContent = ''; v.unused.textContent = ''; return; }
    var c = info.yours, rc = info.rec, both = TR.cuts;
    var said = trKept(c) ? 'your numbers keep bases ' + c.start + '-' + c.end + ' (' + trNum(c.length) + ' of ' + trNum(r.n) + ')'
                         : 'your numbers cut away the whole read';
    v.keep.textContent = said;
    var same = both.yours.qv === both.rec.qv && both.yours.win === both.rec.win;
    v.rec.textContent = same ? '(= the recommended numbers)' :
      'recommended: ' + (trKept(rc) ? rc.start + '-' + rc.end + ' (' + trNum(rc.length) + ')' : 'nothing');
    v.unused.textContent = info.used ? '' : 'not used: the other ' + (r.dir === 'F' ? 'forward' : 'reverse') + ' read of this sample keeps more';
    var label = 'Trace of ' + r.file + ': ' + said;
    if (v.det) v.det.setAttribute('aria-label', label);
    if (v.over) v.over.setAttribute('aria-label', 'Quality of every base of ' + r.file + ': ' + said);
  }
  function trDraw(v) {
    v.raf = 0;
    if (v.det) trDrawDetail(v);
    if (v.over) trDrawOver(v);
    trHead(v);
  }
  function trSchedule(v) { if (!v.raf) v.raf = requestAnimationFrame(function () { trDraw(v); }); }
  function trDrawAll() { TR.views.forEach(trDraw); }

  function trWire(v) {
    if (v.det) {
      var drag = null;
      v.det.addEventListener('pointerdown', function (e) {
        drag = { x: e.clientX, s0: v.s0 };
        try { v.det.setPointerCapture(e.pointerId); } catch (err) { /* not important */ }
        v.det.classList.add('dragging');
      });
      v.det.addEventListener('pointermove', function (e) {
        if (!drag || drag.s0 === null) return;
        v.s0 = drag.s0 - (e.clientX - drag.x) / TR_PX; v.moved = true; trSchedule(v);
      });
      var end = function () { drag = null; v.det.classList.remove('dragging'); };
      v.det.addEventListener('pointerup', end);
      v.det.addEventListener('pointercancel', end);
      v.det.addEventListener('wheel', function (e) {
        var d = Math.abs(e.deltaX) > Math.abs(e.deltaY) ? e.deltaX : (e.shiftKey ? e.deltaY : 0);
        if (!d || v.s0 === null) return;
        e.preventDefault(); v.s0 += d / TR_PX; v.moved = true; trSchedule(v);
      }, { passive: false });
    }
    if (v.over && v.det) {
      var down = false;
      var go = function (e) {
        var rect = v.over.getBoundingClientRect();
        var i = Math.round((e.clientX - rect.left - TR_OVER_L) / Math.max(1, rect.width - TR_OVER_L - TR_OVER_R) * v.r.n + 0.5);
        i = Math.max(1, Math.min(v.r.n, i));
        if (!v.det.clientWidth) return;
        trCenter(v, trScan(v.r, i)); v.moved = true; trSchedule(v);
      };
      v.over.addEventListener('pointerdown', function (e) {
        down = true;
        try { v.over.setPointerCapture(e.pointerId); } catch (err) { /* not important */ }
        go(e);
      });
      v.over.addEventListener('pointermove', function (e) { if (down) go(e); });
      v.over.addEventListener('pointerup', function () { down = false; });
      v.over.addEventListener('pointercancel', function () { down = false; });
    }
  }
  // the buttons under each trace: to your first cut, back, on, to your last cut
  document.addEventListener('click', function (e) {
    var el = e.target.closest('[data-tr-go]');
    if (!el) return;
    var v = TR.views[parseInt(el.getAttribute('data-tr-read'), 10)];
    if (!v || !v.det || !v.det.clientWidth) return;
    var what = el.getAttribute('data-tr-go'), c = trCut(v.r.i, 'yours'), vis = trVisible(v);
    if (v.s0 === null) trStart(v);
    if (what === 'start') trCenter(v, trKept(c) ? trEdge(v.r, c.start - 1) : trScan(v.r, 1), 0.35);
    else if (what === 'end') trCenter(v, trKept(c) ? trEdge(v.r, c.end) : trScan(v.r, v.r.n), 0.65);
    else if (what === 'back') { v.s0 -= vis * 0.6; trClamp(v); }
    else if (what === 'on') { v.s0 += vis * 0.6; trClamp(v); }
    v.moved = true; trSchedule(v);
  });

  function trBuild(sameSample) {
    var box = document.getElementById('tp-trace-view');
    if (!box) return;
    if (!TR.observing) {
      TR.observing = true;
      if (window.ResizeObserver) new ResizeObserver(function () { trDrawAll(); }).observe(box);
      else window.addEventListener('resize', trDrawAll);
    }
    var before = {};
    if (sameSample) TR.views.forEach(function (v) { before[v.r.dir + '|' + v.r.file] = v; });
    box.textContent = '';
    TR.views = [];
    if (TR.key && !TR.reads.length) box.appendChild(trEl('p', 'tp-trace-msg', 'This sample has no reads.'));
    TR.reads.forEach(function (r, idx) {
      var sec = trEl('section', 'tp-trace');
      var head = trEl('div', 'tp-trace-head');
      head.appendChild(trEl('span', 'tp-dir ' + (r.dir === 'F' ? 'f' : 'r'), r.dir === 'F' ? 'F' : 'R'));
      head.appendChild(trEl('span', 'tp-trace-file', r.file + (r.dir === 'F' ? ' - forward read' : ' - reverse read')));
      var keep = trEl('span', 'tp-trace-keep'), rec = trEl('span', 'tp-trace-rec'), unused = trEl('span', 'tp-trace-unused');
      head.appendChild(keep); head.appendChild(rec); head.appendChild(unused);
      sec.appendChild(head);
      var v = { r: r, over: null, det: null, keep: keep, rec: rec, unused: unused, s0: null, moved: false, raf: 0 };
      if (r.error) sec.appendChild(trEl('p', 'tp-trace-msg', 'Cannot draw this read: ' + r.error + '.'));
      if (r.qv && r.qv.length) {
        v.over = trEl('canvas', 'tp-trace-over');
        v.over.setAttribute('role', 'img');
        v.over.title = 'Click or drag to move the trace below to this part of the read';
        sec.appendChild(v.over);
      }
      if (!r.error && r.ploc && r.ploc.length && r.A && r.A.length) {
        v.det = trEl('canvas', 'tp-trace-detail');
        v.det.setAttribute('role', 'img');
        sec.appendChild(v.det);
        var tools = trEl('div', 'tp-trace-tools');
        [['start', '\u21E4 Your first cut'], ['back', '\u25C0 Back'], ['on', 'On \u25B6'], ['end', 'Your last cut \u21E5']].forEach(function (b) {
          var btn = trEl('button', 'tp-mini-btn', b[1]);
          btn.type = 'button';
          btn.setAttribute('data-tr-go', b[0]); btn.setAttribute('data-tr-read', String(idx));
          tools.appendChild(btn);
        });
        tools.appendChild(trEl('span', 'tp-help', 'Drag the trace sideways, or click the strip above it, to move along the read.'));
        sec.appendChild(tools);
        var old = before[r.dir + '|' + r.file];
        if (old && old.moved) { v.s0 = old.s0; v.moved = true; }
      }
      box.appendChild(sec);
      TR.views.push(v);
      trWire(v);
    });
    trDrawAll();
  }

  whenShiny(function () {
    Shiny.addCustomMessageHandler('tp-traces', function (msg) {
      var same = !!msg.key && msg.key === TR.key;
      TR.key = msg.key || null;
      TR.reads = msg.reads || [];
      TR.reads.forEach(function (r) {
        r.gmax = 0;
        ['A', 'C', 'G', 'T'].forEach(function (b) {
          var a = r[b] || [];
          for (var k = 0; k < a.length; k++) if (a[k] > r.gmax) r.gmax = a[k];
        });
      });
      trBuild(same);
    });
    Shiny.addCustomMessageHandler('tp-trace-cuts', function (msg) {
      TR.cuts = msg;
      if (msg.key !== TR.key) return;
      TR.views.forEach(function (v) { if (!v.moved) v.s0 = null; });   // follow your first cut
      trDrawAll();
    });
  });

  // When the app has been stopped, say so in plain words
  onShinyEvent('shiny:disconnected', function () {
    if (document.getElementById('tp-bye')) return;
    var d = document.createElement('div');
    d.id = 'tp-bye';
    d.innerHTML = '<div class="tp-bye-box"><img src="logo-small.svg" alt="" width="72" height="72">' +
      '<h2>TaxaPeak has stopped</h2>' +
      '<p>The program behind this page is no longer running. Your result files are safe in your results folder.</p>' +
      '<p>To continue, start TaxaPeak again from the Desktop shortcut, then close this tab.</p></div>';
    document.body.appendChild(d);
  });
})();
