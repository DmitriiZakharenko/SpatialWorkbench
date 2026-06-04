/* ============================================================================
   custom.js — SpatialWorkbench client-side helpers
   ============================================================================ */

(function () {
  'use strict';

  /* ── Bootstrap tooltip initialisation ────────────────────────────────────── */
  document.addEventListener('DOMContentLoaded', function () {
    var tooltipTriggerList = [].slice.call(
      document.querySelectorAll('[data-bs-toggle="tooltip"]')
    );
    tooltipTriggerList.forEach(function (el) {
      new bootstrap.Tooltip(el, { trigger: 'hover focus' });
    });
  });

  /* ── Full-screen toggle for plot cards ────────────────────────────────────── */
  document.addEventListener('click', function (e) {
    var btn = e.target.closest('.fullscreen-toggle');
    if (!btn) return;
    var card = btn.closest('.card');
    if (!card) return;
    card.classList.toggle('card-fullscreen');
    var icon = btn.querySelector('i');
    if (icon) {
      icon.classList.toggle('fa-expand');
      icon.classList.toggle('fa-compress');
    }
  });

  /* ── Keyboard shortcuts ───────────────────────────────────────────────────── */
  document.addEventListener('keydown', function (e) {
    // Ctrl/Cmd + K → focus gene search
    if ((e.ctrlKey || e.metaKey) && e.key === 'k') {
      e.preventDefault();
      var geneinput = document.querySelector('.selectize-input input');
      if (geneinput) geneinput.focus();
    }
  });

  /* ── Plotly: propagate lasso selection to Shiny ────────────────────────────── */
  // This supplements the built-in plotly event handling
  $(document).on('shiny:connected', function () {
    // Ensure plotly events fire even after redraws
    $(document).on('plotly_afterplot', '.js-plotly-plot', function () {
      var plotId = this.id;
      var plotEl = document.getElementById(plotId);
      if (plotEl && plotEl._fullLayout) {
        // Re-register selection event listener if needed
        plotEl.on('plotly_selected', function (eventData) {
          if (eventData && eventData.points) {
            Shiny.setInputValue(plotId + '_selected_points', {
              x: eventData.points.map(function (p) { return p.x; }),
              y: eventData.points.map(function (p) { return p.y; })
            });
          }
        });
      }
    });
  });

  /* ── Auto-resize plotly on sidebar toggle ──────────────────────────────────── */
  var resizeTimer;
  var sidebarToggle = document.querySelector('.bslib-sidebar-toggle');
  if (sidebarToggle) {
    sidebarToggle.addEventListener('click', function () {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(function () {
        window.dispatchEvent(new Event('resize'));
      }, 350);
    });
  }

  /* ── Download button ripple feedback ──────────────────────────────────────── */
  document.addEventListener('click', function (e) {
    var btn = e.target.closest('.btn');
    if (!btn || !btn.href) return;
    var orig = btn.textContent.trim();
    if (btn.href.includes('download')) {
      btn.disabled = true;
      btn.textContent = '⏳ Preparing…';
      setTimeout(function () {
        btn.disabled   = false;
        btn.textContent = orig;
      }, 3000);
    }
  });

  /* ── Theme toggle (dark mode placeholder) ─────────────────────────────────── */
  window.SpatialWorkbench = {
    version: '0.1.0',
    toggleDarkMode: function () {
      document.body.classList.toggle('dark-mode');
    }
  };

})();
