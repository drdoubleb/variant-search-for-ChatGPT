/*
 * The Cancer Prevalence card (script.js): how common a change is in one
 * cohort, and where it has been seen in every cBioPortal study that has
 * mutation data.
 *
 * The card used to ask one cohort, MSK-IMPACT 2017, and say of VHL G93R only
 * "not seen in this cohort" — while two tumors of the China Pan-cancer study
 * carry it. The cohort is now MSK-IMPACT 50K, whose tumors went through four
 * versions of the panel: a gene's denominator is the tumors sequenced for it.
 *
 * The fixture is what cBioPortal's API answered in December 2026: every VHL
 * mutation recorded at residues 92–94 in any study, a few other VHL rows, the
 * samples' tumor types, the studies with their molecular profiles (23 studies,
 * 22 of them with mutation data), and the four panels' gene lists cut down to
 * a few genes of each kind of coverage.
 *
 * Run with: node tests/cbioportal-all-studies.test.js
 */
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { parseHTML } from 'linkedom';

// Imported before a document exists, so the page's own start-up stays inert.
await import('../script.js');
const {
    CBIOPORTAL_ALL_STUDIES, cbioportalCatalogFrom, planCbioportalRequests,
    newCbioportalTally, tallyCbioportalRows, summariseCbioportalTally,
    searchCbioportalAllStudies, countCbioportalCancerTypes, evenlySpaced,
    cbioportalAllStudiesForAi, renderCbioportalAllStudies, createCbioportalCard,
    CBIOPORTAL_STUDY, cbioportalPanelGenesFrom, cbioportalProfiledSamples
} = globalThis.__variantSearchHelpers;

const fx = JSON.parse(readFileSync(new URL('./fixtures/cbioportal-vhl-residue-93.json', import.meta.url), 'utf8'));
const MUTATION_PROFILES = fx.profiles.filter(p => p.molecularAlterationType === 'MUTATION_EXTENDED').map(p => p.molecularProfileId);
const ORIGIMED = { id: 'pan_origimed_2020', name: 'China Pan-cancer (OrigiMed, Nature 2022)', samples: 2, studySamples: 10194 };

const catalog = cbioportalCatalogFrom(fx.profiles, fx.studies);
const tallied = (proteinChange, rows = fx.mutations) => {
    const tally = newCbioportalTally(proteinChange);
    tallyCbioportalRows(tally, rows);
    return summariseCbioportalTally(tally, catalog);
};

// --- which studies are searched ---------------------------------------------

assert.equal(MUTATION_PROFILES.length, 22);
assert.deepEqual(catalog.profiles.map(p => p.id), MUTATION_PROFILES, 'only the mutation profiles: no copy-number or structural-variant data');
assert.ok(!catalog.profiles.some(p => p.studyId === 'braf_msk_archer_2024'), 'a study with no mutation data is not searched');
assert.deepEqual(catalog.studies.get('pan_origimed_2020'), { name: ORIGIMED.name, samples: 10194 });
// kirc_tcga has 538 samples, 451 of them sequenced: the 451 are the ones a mutation can be seen in.
assert.equal(catalog.studies.get('kirc_tcga').samples, 451);
assert.deepEqual(cbioportalCatalogFrom(null, {}), { profiles: [], studies: new Map() }, 'an answer that is not a list is an empty catalog');

// --- the variant that was reported missing ----------------------------------

const g93r = tallied('p.Gly93Arg');
assert.equal(g93r.variant, 'G93R');
assert.equal(g93r.samples, 2);
assert.deepEqual(g93r.studies, [ORIGIMED]);
assert.deepEqual(g93r.sampleRefs, [
    { sampleId: 'P-6493', studyId: 'pan_origimed_2020' },
    { sampleId: 'P-7356', studyId: 'pan_origimed_2020' }
]);
assert.equal(g93r.germlineSamples, 0);
assert.equal(g93r.geneMutations, fx.mutations.length);
assert.equal(g93r.residues, 'residue 93');
// What else has been seen at residue 93 — and nothing that only neighbours it
// (E94*, E94Rfs*38 and the rest of residue 94 are in the fixture).
assert.deepEqual(g93r.otherChanges, [
    { change: 'G93V', samples: 4 },
    { change: 'D92_G93dup', samples: 1 },
    { change: 'G93Afs*66', samples: 1 },
    { change: 'G93Tfs*67', samples: 1 }
]);
assert.deepEqual(tallied('G93R'), g93r, 'one-letter and three-letter spellings are the same search');

// --- a sample that is in several studies is one sample ------------------------

// G93V: eight rows, four tumors. TCGA-BP-5007-01 is in two TCGA studies and
// P-0006334-T01-IM5 in four MSK ones.
const g93v = tallied('G93V');
assert.equal(fx.mutations.filter(m => m.proteinChange === 'G93V').length, 8);
assert.equal(g93v.samples, 4);
assert.equal(g93v.studies.length, 8);
assert.equal(g93v.studies.reduce((sum, study) => sum + study.samples, 0), 8, 'each study still lists what it holds');
assert.deepEqual(g93v.sampleRefs.map(ref => ref.sampleId).sort(), ['C3N-00244-02', 'P-0006334-T01-IM5', 'P-7453', 'TCGA-BP-5007-01']);
assert.equal(g93v.otherChanges[0].change, 'G93R', 'the variant asked about is not among the others');

// A frameshift is found under cBioPortal's spelling of it.
const frameshift = tallied('p.Gly93AlafsTer66');
assert.equal(frameshift.samples, 1);
assert.deepEqual(frameshift.studies.map(study => study.id).sort(), ['msk_impact_50k_2026', 'msk_met_2021']);

// Not there: no sample, no study, and no list of other changes to show.
const absent = tallied('R82P');
assert.deepEqual([absent.samples, absent.studies, absent.otherChanges], [0, [], []]);

// A change over several residues is set beside everything overlapping them.
const range = tallied('p.Asp92_Gly93dup');
assert.equal(range.residues, 'residues 92–93');
assert.ok(range.otherChanges.some(other => other.change === 'G93R') && range.otherChanges.some(other => /^D92/.test(other.change)));

// Germline calls are counted apart: a variant "seen" 3 times in tumors is not one inherited 3 times.
const germline = tallied('G93R', [
    { sampleId: 'A', studyId: 'kirc_tcga', proteinChange: 'G93R', mutationStatus: 'GERMLINE' },
    { sampleId: 'A', studyId: 'kirc_tcga_pub', proteinChange: 'p.G93R', mutationStatus: 'Somatic' },
    { sampleId: 'B', studyId: 'kirc_tcga', proteinChange: 'G93R', mutationStatus: 'NA' },
    { sampleId: '', studyId: 'kirc_tcga', proteinChange: 'G93R' },
    { sampleId: 'C', studyId: 'kirc_tcga', proteinChange: '' },
    { sampleId: 'D', studyId: 'a_study_cbioportal_did_not_list', proteinChange: 'G93R' }
]);
assert.deepEqual([germline.samples, germline.germlineSamples, germline.geneMutations], [3, 1, 5]);
assert.deepEqual(germline.studies.find(study => study.id === 'a_study_cbioportal_did_not_list'),
    { id: 'a_study_cbioportal_did_not_list', name: 'a_study_cbioportal_did_not_list', samples: 1, studySamples: 0 });

// Too many carriers to ask about: a thousand spread through the list, not its first thousand.
{
    const ids = Array.from({ length: 4094 }, (_, i) => i);
    const picked = evenlySpaced(ids, 1000);
    assert.equal(picked.length, 1000);
    assert.equal(new Set(picked).size, 1000);
    assert.deepEqual([picked[0], picked[1], picked[999]], [0, 4, 4089]);
    assert.equal(evenlySpaced(ids.slice(0, 1000), 1000).length, 1000);
    assert.deepEqual(evenlySpaced([1, 2, 3], 1000), [1, 2, 3]);
}

// --- how the download is split ------------------------------------------------

const everyProfileOnce = groups => assert.deepEqual(groups.flat().sort(), [...MUTATION_PROFILES].sort());
const one = planCbioportalRequests(catalog, 4650);              // VHL
assert.equal(one.length, 1);
everyProfileOnce(one);
const eight = planCbioportalRequests(catalog, 150926);          // TP53
assert.equal(eight.length, Math.ceil(150926 / CBIOPORTAL_ALL_STUDIES.rowsPerRequest));
everyProfileOnce(eight);
// The 54,331-sample study is a request of its own, not one more in a full group.
assert.deepEqual(eight.find(group => group.includes('msk_impact_50k_2026_mutations')), ['msk_impact_50k_2026_mutations']);
assert.equal(planCbioportalRequests(catalog, 0).length, 1);
assert.equal(planCbioportalRequests(catalog, NaN).length, CBIOPORTAL_ALL_STUDIES.maxRequests, 'an unknown size is planned for as the largest');
assert.equal(planCbioportalRequests(catalog, 1e9).length, CBIOPORTAL_ALL_STUDIES.maxRequests);
everyProfileOnce(planCbioportalRequests(catalog, 1e9));
assert.equal(planCbioportalRequests({ profiles: catalog.profiles.slice(0, 3), studies: new Map() }, 1e9).length, 3, 'never more requests than studies');
assert.deepEqual(planCbioportalRequests({ profiles: [], studies: new Map() }, 100), []);

// --- the cohort, and how many of its tumors were sequenced for a gene ---------

assert.equal(CBIOPORTAL_STUDY.id, 'msk_impact_50k_2026');
assert.equal(Object.values(CBIOPORTAL_STUDY.panels).reduce((sum, n) => sum + n, 0), CBIOPORTAL_STUDY.totalSamples,
    'every tumor went through one version of the panel');
{
    // (These are the numbers cBioPortal itself gives as "profiled" for each gene.)
    const panelGenes = cbioportalPanelGenesFrom(fx.panels);
    const sequencedFor = entrez => cbioportalProfiledSamples(panelGenes, entrez);
    assert.equal(sequencedFor(7428), 54331, 'VHL: on every version');
    assert.equal(sequencedFor(29123), 51732, 'ANKRD11: from the 410-gene version on');
    assert.equal(sequencedFor(4913), 42366, 'NTHL1: from the 468-gene version on');
    assert.equal(sequencedFor(26523), 7817, 'AGO1: the 505-gene version only');
    assert.equal(sequencedFor(2969), 34549, 'GTF2I: the 468-gene version only');
    assert.equal(sequencedFor(7273), 0, 'TTN: on none');
    // One version's gene list missing: the count cannot be given, and is not guessed.
    assert.equal(cbioportalProfiledSamples(cbioportalPanelGenesFrom(fx.panels.slice(1)), 7428), null);
    assert.equal(cbioportalProfiledSamples(cbioportalPanelGenesFrom(null), 7428), null);
}

// --- the search, against a stand-in for cBioPortal's API ---------------------

const realFetch = globalThis.fetch;
const realWarn = console.warn;
// `totalCount`: the header of the count request (null: no header).
// `down(request)`: true where the API answers 500.
const GENES = { VHL: 7428, NTHL1: 4913, TTN: 7273 };
const COHORT_ROWS = `molecular-profiles/${CBIOPORTAL_STUDY.profileId}/mutations/fetch`;
function cbioportal({ totalCount = String(fx.mutations.length), down = () => false } = {}) {
    const asked = [];
    const json = (body, status = 200) => new Response(JSON.stringify(body), { status, headers: { 'Content-Type': 'application/json' } });
    globalThis.fetch = async (address, options = {}) => {
        const url = new URL(String(address));
        const request = {
            path: url.pathname.replace(/^\/api\//, ''),
            projection: url.searchParams.get('projection'),
            body: options.body ? JSON.parse(options.body) : null
        };
        asked.push(request);
        if (down(request)) return json({ message: 'Internal Server Error' }, 500);
        const { path, projection, body } = request;
        const symbol = (path.match(/^genes\/(\w+)$/) || [])[1];
        if (symbol) {
            return GENES[symbol]
                ? json({ entrezGeneId: GENES[symbol], hugoGeneSymbol: symbol, type: 'protein-coding' })
                : json({ message: 'Gene not found' }, 404);
        }
        if (path === 'molecular-profiles') return json(fx.profiles);
        if (path === 'studies') return json(fx.studies);
        if (path === 'gene-panels/fetch') return json(fx.panels.filter(panel => body.includes(panel.genePanelId)));
        const ofGene = m => body.entrezGeneIds.includes(m.entrezGeneId);
        if (path === 'mutations/fetch') {
            if (projection === 'META') return new Response(null, { status: 200, headers: totalCount === null ? {} : { 'total-count': totalCount } });
            return json(fx.mutations.filter(m => ofGene(m) && body.molecularProfileIds.includes(m.molecularProfileId)));
        }
        if (path === COHORT_ROWS) {
            assert.equal(body.sampleListId, CBIOPORTAL_STUDY.sampleListId);
            return json(fx.mutations.filter(m => ofGene(m) && m.studyId === CBIOPORTAL_STUDY.id));
        }
        if (path === 'clinical-data/fetch') {
            return json(fx.clinical.filter(row => body.identifiers.some(i => i.entityId === row.sampleId && i.studyId === row.studyId)));
        }
        return json({ message: 'Not Found' }, 404);
    };
    asked.of = (path, projection) => asked.filter(r => r.path === path && (projection === undefined || r.projection === projection));
    return asked;
}
const stripped = found => ({ ...found, studiesTotal: undefined, studiesSearched: undefined });
// An element's text as it reads on the page: its pieces apart, not run together.
const shown = (el) => {
    const pieces = [];
    const walk = (node) => {
        for (const child of node.childNodes) {
            if (child.nodeType === 3) pieces.push(child.textContent);
            else walk(child);
        }
    };
    walk(el);
    return pieces.join(' ').replace(/\s+/g, ' ').trim();
};

try {
    console.warn = () => {};

    // The list of studies could not be had: nothing is searched, and nothing is
    // remembered — the next lookup asks for the list again.
    {
        const asked = cbioportal({ down: r => r.path === 'studies' });
        await assert.rejects(searchCbioportalAllStudies(7428, 'p.Gly93Arg'), /cBioPortal studies fetch failed \(500\)/);
        assert.equal(asked.of('mutations/fetch').length, 0);
    }

    // VHL: counted, then read in one request.
    {
        const asked = cbioportal();
        const found = await searchCbioportalAllStudies(7428, 'p.Gly93Arg');
        assert.deepEqual(stripped(found), stripped(g93r));
        assert.deepEqual([found.studiesTotal, found.studiesSearched], [22, 22]);
        assert.deepEqual([asked.of('molecular-profiles').length, asked.of('studies').length], [1, 1]);
        assert.equal(asked.of('molecular-profiles')[0].projection, 'SUMMARY');
        assert.equal(asked.of('studies')[0].projection, 'DETAILED');
        assert.deepEqual(asked.of('mutations/fetch').map(r => r.projection), ['META', 'SUMMARY']);
        for (const request of asked.of('mutations/fetch')) assert.deepEqual(request.body.molecularProfileIds.sort(), [...MUTATION_PROFILES].sort());

        // The studies are listed once a page, not once a lookup.
        const again = cbioportal();
        assert.equal((await searchCbioportalAllStudies(7428, 'G93V')).samples, 4);
        assert.deepEqual([again.of('molecular-profiles').length, again.of('studies').length], [0, 0]);
    }

    // A gene the size of TP53: the same answer from eight requests, each study asked once.
    {
        const asked = cbioportal({ totalCount: '150926' });
        const found = await searchCbioportalAllStudies(7428, 'G93V');
        assert.deepEqual(stripped(found), stripped(g93v));
        const reads = asked.of('mutations/fetch', 'SUMMARY');
        assert.equal(reads.length, 8);
        assert.deepEqual(reads.flatMap(r => r.body.molecularProfileIds).sort(), [...MUTATION_PROFILES].sort());
        assert.deepEqual([found.studiesTotal, found.studiesSearched], [22, 22]);
    }

    // No count in the answer (a proxy that drops the header): read as if it were the largest gene.
    {
        const asked = cbioportal({ totalCount: null });
        assert.equal((await searchCbioportalAllStudies(7428, 'G93R')).samples, 2);
        assert.equal(asked.of('mutations/fetch', 'SUMMARY').length, CBIOPORTAL_ALL_STUDIES.maxRequests);
    }

    // One request fails, and fails again on the retry — the one holding the only
    // study with G93R. The search says how many studies it read, and does not
    // call the variant absent from cBioPortal.
    {
        const holdsOrigimed = r => r.projection === 'SUMMARY' && r.body.molecularProfileIds.includes('pan_origimed_2020_mutations');
        const asked = cbioportal({ totalCount: '150926', down: holdsOrigimed });
        const found = await searchCbioportalAllStudies(7428, 'G93R');
        const failed = asked.filter(holdsOrigimed);
        assert.equal(failed.length, 2, 'asked twice');
        assert.equal(found.samples, 0);
        assert.equal(found.studiesTotal, 22);
        assert.equal(found.studiesSearched, 22 - failed[0].body.molecularProfileIds.length);
        assert.ok(found.studiesSearched < 22);

        const { document } = parseHTML('<html><body><div id="s"></div></body></html>');
        globalThis.document = document;
        const section = document.getElementById('s');
        renderCbioportalAllStudies(section, { gene: 'VHL', found });
        const text = shown(section);
        assert.match(text, new RegExp(`Only ${found.studiesSearched} of the 22 studies answered, so this search is incomplete\\.`));
        assert.match(text, /G93R: not found in the studies that answered/);
        assert.doesNotMatch(text, /not found in any study/);
        assert.equal(cbioportalAllStudiesForAi('VHL', found, [], 0).studies_searched, found.studiesSearched);
    }

    // The card has the cohort's rows already: they are read from there, the
    // cohort's profile is in no request, and it is one of the studies searched.
    {
        const cohortRows = fx.mutations.filter(m => m.studyId === CBIOPORTAL_STUDY.id);
        const asked = cbioportal();
        const found = await searchCbioportalAllStudies(7428, 'G93V', { profileId: CBIOPORTAL_STUDY.profileId, rows: Promise.resolve(cohortRows) });
        assert.deepEqual(stripped(found), stripped(g93v));
        assert.deepEqual([found.studiesTotal, found.studiesSearched], [22, 22]);
        assert.ok(found.studies.some(study => study.id === CBIOPORTAL_STUDY.id));
        assert.deepEqual(asked.of('mutations/fetch').map(r => r.projection), ['META', 'SUMMARY']);
        for (const request of asked.of('mutations/fetch')) {
            assert.equal(request.body.molecularProfileIds.length, 21);
            assert.ok(!request.body.molecularProfileIds.includes(CBIOPORTAL_STUDY.profileId));
        }

        // Those rows could not be had: one study short, and said to be.
        cbioportal();
        const short = await searchCbioportalAllStudies(7428, 'G93V', { profileId: CBIOPORTAL_STUDY.profileId, rows: Promise.reject(new Error('cBioPortal mutations fetch failed (500)')) });
        assert.deepEqual([short.studiesTotal, short.studiesSearched], [22, 21]);
        assert.ok(!short.studies.some(study => study.id === CBIOPORTAL_STUDY.id));
        assert.equal(short.samples, 4, 'the tumor is in three other MSK studies, which were read');
    }

    // Nothing could be read at all: that is a failure, not "not found".
    {
        cbioportal({ down: r => r.projection === 'SUMMARY' && r.path === 'mutations/fetch' });
        await assert.rejects(searchCbioportalAllStudies(7428, 'G93R'), /cBioPortal mutations fetch failed/);
        const asked = cbioportal({ down: r => r.projection === 'META' });
        await assert.rejects(searchCbioportalAllStudies(7428, 'G93R'), /cBioPortal mutation count failed \(500\)/);
        assert.equal(asked.of('mutations/fetch', 'SUMMARY').length, 0, 'no rows are asked of an API that could not count them');
    }

    // --- what the card shows ---------------------------------------------------

    const { document } = parseHTML('<html><body><div id="cards"></div><div id="s"></div></body></html>');
    globalThis.document = document;

    // The section on its own: where G93R was seen, in what, and what else is at residue 93.
    {
        cbioportal();
        const found = await searchCbioportalAllStudies(7428, 'p.Gly93Arg');
        const types = countCbioportalCancerTypes(new Map([['P-6493', 'Kidney Renal Cell Carcinoma'], ['P-7356', 'Kidney Renal Cell Carcinoma'], ['other', 'Melanoma']]), found.sampleRefs);
        assert.deepEqual(types, [['Kidney Renal Cell Carcinoma', 2]], 'only the samples asked about are counted');
        const section = document.getElementById('s');
        renderCbioportalAllStudies(section, { gene: 'VHL', found, cancerTypes: types });
        const text = shown(section);
        assert.match(text, /^All cBioPortal studies 22 studies with mutation data · 75 VHL mutations read/);
        assert.match(text, /G93R: 2 samples in 1 study China Pan-cancer \(OrigiMed, Nature 2022\) ↗ — 2 of 10,194 samples/);
        assert.match(text, /Tumor types with G93R, all studies: Kidney Renal Cell Carcinoma \(2\)/);
        assert.match(text, /Other VHL changes at residue 93 \(4\) G93V — 4 samples D92_G93dup — 1 sample G93Afs\*66 — 1 sample G93Tfs\*67 — 1 sample/);
        assert.match(text, /each sample ID is counted once.*these are sightings, not a prevalence/);
        assert.doesNotMatch(text, /incomplete/);
        const links = [...section.querySelectorAll('a')].map(a => [a.getAttribute('href'), a.getAttribute('target'), a.getAttribute('rel')]);
        assert.deepEqual(links, [['https://www.cbioportal.org/results?cancer_study_list=pan_origimed_2020&gene_list=VHL', '_blank', 'noopener noreferrer']]);

        // Eight studies: five listed, the rest folded away, the largest share first.
        const many = await searchCbioportalAllStudies(7428, 'G93V');
        renderCbioportalAllStudies(section, { gene: 'VHL', found: many });
        assert.match(shown(section), /G93V: 4 samples in 8 studies/);
        assert.equal(section.querySelectorAll('ul')[0].querySelectorAll('li').length, CBIOPORTAL_ALL_STUDIES.studiesShown);
        assert.equal(shown(section.querySelector('details summary')), '3 more studies');
        assert.equal(section.querySelectorAll('a').length, 8);

        // Not found anywhere, with every study read.
        renderCbioportalAllStudies(section, { gene: 'VHL', found: await searchCbioportalAllStudies(7428, 'R82P') });
        assert.match(shown(section), /R82P: not found in any study/);
        assert.equal(section.querySelectorAll('ul, details, a').length, 0);

        // A hotspot has more carriers than are asked their tumor type: the card says of how many it speaks.
        renderCbioportalAllStudies(section, { gene: 'VHL', found: { ...found, samples: 4094 }, cancerTypes: [['Melanoma', 395]], cancerTypeSamples: 1000 });
        assert.match(shown(section), /Tumor types with G93R, all studies \(1,000 of the 4,094 samples\): Melanoma \(395\)/);
        assert.equal(cbioportalAllStudiesForAi('VHL', { ...found, samples: 4094 }, [['Melanoma', 395]], 1000).cancer_type_breakdown_capped, true);

        // Study names are cBioPortal's text, not markup.
        renderCbioportalAllStudies(section, { gene: 'VHL', found: { ...found, studies: [{ ...ORIGIMED, name: '<img src=x onerror=alert(1)>' }] } });
        assert.equal(section.querySelectorAll('img').length, 0);
        assert.match(shown(section), /<img src=x onerror=alert\(1\)> ↗/);

        // What the AI review is given.
        const forAi = cbioportalAllStudiesForAi('VHL', found, types, 2);
        assert.deepEqual(
            [forAi.gene, forAi.variant, forAi.studies_with_mutation_data, forAi.studies_searched, forAi.gene_mutation_records_read,
                forAi.variant_samples, forAi.variant_samples_called_germline, forAi.variant_studies_total],
            ['VHL', 'G93R', 22, 22, 75, 2, 0, 1]);
        assert.deepEqual(forAi.variant_studies, [{ study_id: 'pan_origimed_2020', name: ORIGIMED.name, variant_samples: 2, sequenced_samples: 10194 }]);
        assert.deepEqual(forAi.cancer_type_breakdown, [{ cancer_type: 'Kidney Renal Cell Carcinoma', count: 2 }]);
        assert.deepEqual([forAi.cancer_type_breakdown_samples, forAi.cancer_type_breakdown_capped], [2, false]);
        assert.deepEqual(forAi.other_changes_at_same_residues, { residues: 'residue 93', total: 4, changes: found.otherChanges });
        assert.equal('sampleRefs' in forAi, false, 'sample IDs stay out of the prompt');
        assert.doesNotMatch(JSON.stringify(forAi), /P-6493/);
    }

    const settled = async (done, what) => {
        for (let i = 0; i < 200 && !done(); i++) await new Promise(resolve => setTimeout(resolve, 10));
        assert.ok(done(), what);
    };

    // Which versions of the panel have the gene could not be asked: the whole
    // cohort stands in as the denominator, and the card says that it does.
    // (First of the card's tests: once the gene lists are had, they are kept.)
    {
        cbioportal({ down: r => r.path === 'gene-panels/fetch' });
        const extras = {};
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'VHL', proteinChange: '', extras });
        await settled(() => extras.cbioportal_prevalence, 'the cohort part finished');
        assert.match(shown(card), /VHL mutated: 10 of 54,331 tumors \(0\.02%\) Which versions of the panel have VHL could not be checked: if not all do, these percentages are too low\./);
        assert.equal(extras.cbioportal_prevalence.gene_profiled_samples, null);
        card.remove();
    }

    // The whole card for VHL p.Gly93Arg: the cohort says how common VHL changes
    // are and that it has not seen this one, and the search of every study
    // says where it is.
    {
        const asked = cbioportal();
        const container = document.getElementById('cards');
        const extras = {};
        const card = createCbioportalCard({ container, gene: 'VHL', proteinChange: 'p.Gly93Arg', extras });
        assert.match(shown(card), /Searching every cBioPortal study for G93R…/);
        await settled(() => extras.cbioportal_prevalence && extras.cbioportal_all_studies, 'both parts of the card finished');
        const text = shown(card);
        assert.match(text, /MSK-IMPACT 50K · 54,331 sequenced tumors \(cBioPortal\)/);
        assert.match(text, /VHL mutated: 10 of 54,331 tumors \(0\.02%\) G93R: not seen in this cohort/);
        assert.doesNotMatch(text, /could not be checked|went through a version/);
        assert.match(text, /Source: cBioPortal \(MSK-IMPACT 50K, Bandlamudi et al\., Cancer Cell 2026: one institution's clinical tumor sequencing/);
        assert.equal(card.querySelector('a').getAttribute('href'), 'https://www.cbioportal.org/results?cancer_study_list=msk_impact_50k_2026&gene_list=VHL');
        assert.deepEqual(extras.cbioportal_prevalence.study,
            { id: 'msk_impact_50k_2026', name: 'MSK-IMPACT 50K', citation: 'Bandlamudi et al., Cancer Cell 2026', total_samples: 54331 });
        assert.deepEqual([extras.cbioportal_prevalence.gene_profiled_samples, extras.cbioportal_prevalence.gene_mutant_samples], [54331, 10]);
        // The cohort's rows were downloaded once, and the search of every study
        // read them without asking for them again.
        assert.equal(asked.of(COHORT_ROWS).length, 1);
        assert.ok(asked.of('mutations/fetch').every(r => !r.body.molecularProfileIds.includes(CBIOPORTAL_STUDY.profileId)));
        assert.equal(extras.cbioportal_all_studies.studies_searched, 22);
        assert.match(text, /All cBioPortal studies .* G93R: 2 samples in 1 study China Pan-cancer \(OrigiMed, Nature 2022\) ↗ — 2 of 10,194 samples/);
        assert.match(text, /Tumor types with G93R, all studies: Kidney Renal Cell Carcinoma \(2\)/);
        assert.doesNotMatch(text, /Searching every cBioPortal study/);
        assert.equal(extras.cbioportal_prevalence.variant_samples, 0);
        assert.equal(extras.cbioportal_all_studies.variant_samples, 2);
        assert.deepEqual(extras.cbioportal_all_studies.cancer_type_breakdown, [{ cancer_type: 'Kidney Renal Cell Carcinoma', count: 2 }]);
        // Tumor types are asked of the study each sample is in, not of the cohort.
        const typed = asked.of('clinical-data/fetch').map(r => r.body.identifiers);
        assert.ok(typed.some(ids => ids.length === 2 && ids.every(i => i.studyId === 'pan_origimed_2020')));
        assert.ok(typed.some(ids => ids.every(i => i.studyId === 'msk_impact_50k_2026')));
        card.remove();
    }

    // One tumor in 54,331 is a percentage with a digit in it, and one tumor.
    {
        cbioportal();
        const extras = {};
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'VHL', proteinChange: 'G93V', extras });
        await settled(() => extras.cbioportal_prevalence && extras.cbioportal_all_studies, 'both parts of the card finished');
        assert.match(shown(card), /G93V specifically: 1 tumor \(0\.0018% of cohort, 10\.0% of VHL-mutant\)/);
        assert.match(shown(card), /G93V: 4 samples in 8 studies/);
        card.remove();
    }

    // A gene added to the panel later: its denominator is the tumors that went
    // through a version with it, and the card says where the rest are.
    {
        cbioportal();
        const extras = {};
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'NTHL1', proteinChange: '', extras });
        await settled(() => extras.cbioportal_prevalence, 'the cohort part finished');
        assert.match(shown(card), /NTHL1 mutated: 0 of 42,366 tumors sequenced for NTHL1 \(0\.00%\) The cohort's other 11,965 tumors went through a version of the panel without NTHL1\./);
        assert.equal(extras.cbioportal_prevalence.gene_profiled_samples, 42366);
        card.remove();
    }

    // A gene the panel never had: the cohort has nothing to say about it — not
    // "0 of 54,331 tumors", and not "not seen". The other studies are still searched.
    {
        cbioportal();
        const extras = {};
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'TTN', proteinChange: 'p.Ala10Val', extras });
        await settled(() => extras.cbioportal_prevalence && extras.cbioportal_all_studies, 'both parts of the card finished');
        const text = shown(card);
        assert.match(text, /TTN: not on the MSK-IMPACT panel, so this cohort did not sequence it and cannot show how common its changes are\./);
        assert.doesNotMatch(text, /TTN mutated|not seen in this cohort|54,331 tumors \(/);
        assert.match(text, /All cBioPortal studies .* A10V: not found in any study/);
        assert.deepEqual([extras.cbioportal_prevalence.gene_profiled_samples, extras.cbioportal_prevalence.variant], [0, 'A10V']);
        assert.equal('variant_samples' in extras.cbioportal_prevalence, false);
        card.remove();
    }

    // A gene-only lookup has no variant to look for: the card is the cohort's alone.
    {
        const asked = cbioportal();
        const extras = {};
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'VHL', proteinChange: '', extras });
        await settled(() => extras.cbioportal_prevalence, 'the cohort part finished');
        assert.doesNotMatch(shown(card), /All cBioPortal studies|Searching every/);
        assert.equal(asked.of('mutations/fetch').length, 0);
        assert.equal(extras.cbioportal_all_studies, undefined);
        card.remove();
    }

    // The cohort answers and the wider search cannot be made: the card says so
    // beside the cohort's figures, rather than leaving them to stand for all of cBioPortal.
    {
        cbioportal({ down: r => r.path === 'mutations/fetch' });
        const extras = {};
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'VHL', proteinChange: 'G93R', extras });
        await settled(() => extras.cbioportal_prevalence && /could not be searched/.test(shown(card)), 'the failure is shown');
        assert.match(shown(card), /G93R: not seen in this cohort/);
        assert.match(shown(card), /The other cBioPortal studies could not be searched for G93R \(HTTP 500\)\./);
        assert.equal(extras.cbioportal_all_studies, undefined);
        card.remove();
    }

    // cBioPortal does not know the gene: one line, and no search left "in progress".
    {
        cbioportal({ down: r => r.path === 'genes/VHL' });
        const card = createCbioportalCard({ container: document.getElementById('cards'), gene: 'VHL', proteinChange: 'G93R', extras: {} });
        await settled(() => /not found in cBioPortal/.test(shown(card)), 'the gene line is shown');
        assert.doesNotMatch(shown(card), /Searching every cBioPortal study/);
        card.remove();
    }
} finally {
    globalThis.fetch = realFetch;
    console.warn = realWarn;
}

console.log('cBioPortal all-studies tests passed');
