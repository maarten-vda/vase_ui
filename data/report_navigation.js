// Shared by the family and gene templates. Inlined to work offline under file://.
function initialiseReport(selector, ids, fileMap, defaultId, parameter, clearFilters) {
    const perGene = parameter === 'gene';
    const requested = new URLSearchParams(window.location.search).get(parameter);
    const initial = fileMap.has(requested) ? requested : defaultId;
    const links = document.querySelectorAll('.nav-links a');
    for (const link of links) link.dataset.section = link.hash.slice(1);
    const otherView = document.querySelector('.stationary-button');
    otherView.addEventListener('click', event => {
        if (event.button || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
        event.preventDefault();
        reportLoader.navigate(otherView, otherView.textContent.trim());
    });

    // Use the existing colours and score thresholds of each report.
    const colours = perGene
        ? [['#ffcccc', '#cc0000'], ['#fcbf9d', '#994d00'], ['#fff2b3', '#666600']]
        : [['#fee2e2', '#991b1b'], ['#ffedd5', '#9a3412'], ['#fef9c3', '#854d0e']];
    const cutoffs = new Map([
        ['alphamissense_score', [.972, .906, .792]],
        ['varity_r_score', [.915, .842, .675]],
        ['esm1b_score', [14, 12.2, 10.7]],
        ['cadd_phred_score', [Infinity, 30, 26]]
    ]);

    function decorateCell(cell, column, value) {
        if (cutoffs.has(column)) {
            const score = parseFloat(value) * (column === 'esm1b_score' ? -1 : 1);
            const index = cutoffs.get(column).findIndex(threshold => score > threshold);
            if (index === -1) return;
            [cell.style.backgroundColor, cell.style.color] = colours[index];
            cell.style.fontWeight = '700';
        } else if (column === 'impact' && /^(high|moderate|low|modifier)$/i.test(value)) {
            cell.classList.add('impact-' + value.toLowerCase());
        } else if (column === 'filter') {
            if (/^pass$/i.test(value)) cell.classList.add('filter-pass');
            else if (/^gatk|filter/i.test(value)) cell.classList.add('filter-fail');
        } else if (column === 'undiagnosed_variant' && /^(true|1|yes)$/i.test(value)) {
            const star = document.createElement('span');
            star.className = 'undiagnosed-star';
            star.textContent = '★';
            star.title = 'This variant is found in the undiagnosed cohort';
            star.addEventListener('click', () => alert(star.title));
            cell.parentElement.appendChild(star);
        }
    }

    // Prepare only the selected section. On long tables, yield between batches
    // so the browser can render the animation and respond to navigation.
    async function prepareTables(section) {
        if (section.dataset.ready) return;
        let start = performance.now();
        for (const table of section.querySelectorAll('table')) {
            if (!table.tHead || !table.tBodies.length) continue;
            const headers = Array.from(table.tHead.rows[0].cells);
            const names = headers.map(header => header.querySelector('.header-label').textContent.trim().toLowerCase());
            const rows = table.tBodies[0].rows;
            const populated = names.map(() => false);
            for (const row of rows) {
                for (let i = 0; i < names.length; i++) {
                    const cell = row.cells[i];
                    if (!cell) continue;
                    const value = cell.textContent.trim();
                    if (value && value !== '-' && value !== 'N/A') populated[i] = true;
                    decorateCell(cell, names[i], value);
                }
                if (performance.now() - start > 10) {
                    await new Promise(requestAnimationFrame);
                    start = performance.now();
                }
            }
            const hidden = [];
            names.forEach((name, i) => {
                if (!populated[i] || name === 'undiagnosed_variant') {
                    headers[i].style.display = 'none';
                    hidden.push(i);
                }
            });
            if (hidden.length) {
                for (const row of rows) {
                    for (const i of hidden) {
                        if (row.cells[i]) row.cells[i].style.display = 'none';
                    }
                    if (performance.now() - start > 10) {
                        await new Promise(requestAnimationFrame);
                        start = performance.now();
                    }
                }
            }
        }
        for (const button of section.querySelectorAll('.header-tooltip')) {
            button.addEventListener('mouseenter', () => showHeaderTooltip(button));
            button.addEventListener('focus', () => showHeaderTooltip(button));
            button.addEventListener('mouseleave', scheduleCloseHeaderTooltip);
            button.addEventListener('blur', scheduleCloseHeaderTooltip);
        }
        section.dataset.ready = 'true';
    }

    let active = null;
    async function selectSection(id, firstLoad = false) {
        const message = id ? (perGene ? 'Loading gene ' : 'Loading family ') + id : 'Loading variants';
        const targetFile = fileMap.get(id);
        if (targetFile && targetFile !== CURRENT_REPORT_FILE) {
            const targetUrl = new URL(encodeURIComponent(targetFile), window.location.href);
            targetUrl.searchParams.set(parameter, id);
            // The back button should restore the selection visible on this page.
            if (active) selector.value = active.id;
            return reportLoader.navigate(targetUrl, message);
        }

        // Avoid flashing the full screen for quick switches within a file.
        if (firstLoad) reportLoader.show(message);
        const slowLoad = setTimeout(() => reportLoader.show(message), 120);
        selector.disabled = true;
        try {
            const section = document.getElementById(id);
            closeActiveHeaderTooltip();
            if (section) {
                if (section.dataset.ready) clearFilters();
                await prepareTables(section);
                active?.classList.remove('active');
                section.classList.add('active');
                active = section;
                for (const link of links) link.hash = id + '-' + link.dataset.section;
            }
            if (!firstLoad) {
                const url = new URL(window.location.href);
                url.searchParams.set(parameter, id);
                url.hash = '';
                try {
                    history.replaceState(null, '', url.href);
                } catch (error) {
                    // Some browsers disallow changing the query string on file URLs.
                    if (error.name !== 'SecurityError') throw error;
                }
            }
            await new Promise(requestAnimationFrame);
        } finally {
            clearTimeout(slowLoad);
            selector.disabled = false;
            await reportLoader.finish();
        }
    }

    const options = document.createDocumentFragment();
    for (const id of ids) {
        const label = perGene ? id : id.replace(/_/g, ' ').toUpperCase();
        options.append(new Option(label, id, id === initial, id === initial));
    }
    selector.replaceChildren(options);
    for (const section of document.querySelectorAll('.content-wrapper.active')) section.classList.remove('active');
    selector.addEventListener('change', () => selectSection(selector.value));
    window.addEventListener('pageshow', event => {
        if (event.persisted && active) selector.value = active.id;
    });
    return selectSection(initial, true);
}
