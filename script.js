// Test comment added to verify GitHub PR integration.
// Helper mapping from NCBI reference sequence accessions to chromosome names.
// According to NCBI, accessions NC_000001.11 ... NC_000024.10 correspond to chromosomes 1-22, X (23) and Y (24).
// NC_012920.1 corresponds to mitochondrial DNA (MT).
const accessionToChr = (accession) => {
    // Strip version suffix (e.g. ".11")
    const match = accession.match(/^NC_(\d{6})/);
    if (!match) return null;
    const numStr = match[1];
    const num = parseInt(numStr, 10);
    if (num >= 1 && num <= 22) return String(num);
    if (num === 23) return 'X';
    if (num === 24) return 'Y';
    // mitochondria (NC_012920)
    if (num === 12920) return 'MT';
    return null;
};


// RefSeq chromosome accession VERSIONS distinguish the assembly: GRCh38 bumped
// every chromosome's version by one (chr7 is NC_000007.13 in GRCh37 and .14 in
// GRCh38). This lets recoder/SPDI output declare its own assembly, so the
// pipeline lifts GRCh38 coordinates and — critically — leaves GRCh37 ones
// alone. Blanket-lifting everything silently "mapped" already-hg19 positions
// hundreds of kb away (Ensembl's /map does not error when handed a coordinate
// from the wrong assembly; it just returns a wrong answer).
const GRCH37_NC_VERSIONS = {
    1: 10, 2: 11, 3: 11, 4: 11, 5: 9, 6: 11, 7: 13, 8: 10, 9: 11, 10: 10,
    11: 9, 12: 11, 13: 10, 14: 8, 15: 9, 16: 9, 17: 10, 18: 9, 19: 9, 20: 10,
    21: 8, 22: 10, 23: 10, 24: 9
};

// Returns 'GRCh37' | 'GRCh38' | null for an NC_-prefixed string (a full hgvsg
// or SPDI is fine — only the leading accession is read). Null when the
// accession is unversioned, mitochondrial, or not recognisably either build.
function assemblyFromNcAccession(value) {
    const m = String(value || '').match(/^NC_(\d{6})\.(\d+)/);
    if (!m) return null;
    const num = parseInt(m[1], 10);
    const version = parseInt(m[2], 10);
    const v37 = GRCH37_NC_VERSIONS[num];
    if (!v37) return null;
    if (version === v37) return 'GRCh37';
    if (version === v37 + 1) return 'GRCh38';
    return null;
}

// The mitochondrial genome is one sequence in both assemblies — NC_012920.1,
// the revised Cambridge Reference Sequence — so its accession declares no
// build and its coordinates never need lifting. (Ensembl's GRCh37 and
// MyVariant's hg19 both serve it, as "MT" / "chrMT".)
function isMitochondrialAccession(value) {
    return /^NC_012920\.\d+/i.test(String(value || '').trim());
}

// "NC_012920.1:m.8993T>G" (or ":g.") in the chr form the pipeline speaks,
// "chrMT:g.8993T>G"; null for anything else.
function mitochondrialToChr(value) {
    const m = String(value || '').trim().match(/^NC_012920\.\d+:[gm]\.(.+)$/i);
    return m ? `chrMT:g.${m[1]}` : null;
}

// The mitochondrial chromosome under any of the names it arrives by.
function isMitochondrialChromosome(chrom) {
    return /^(?:chr)?MT?$/i.test(String(chrom || '').trim());
}

const DEFAULT_BACKEND_API_BASE_URL = 'https://variant-search-for-chat-gpt.vercel.app';
// The canonical production Vercel host. Any *other* *.vercel.app host is a
// preview/branch deployment.
const PRODUCTION_VERCEL_HOST = 'variant-search-for-chat-gpt.vercel.app';

function trimTrailingSlash(value) {
    return String(value || '').trim().replace(/\/+$/, '');
}

// True when the page is served from a Vercel preview/branch deployment
// (a *.vercel.app host other than the pinned production host).
function isVercelPreviewHost() {
    const host = (typeof window !== 'undefined' && window.location && window.location.hostname) || '';
    return /\.vercel\.app$/i.test(host) && host !== PRODUCTION_VERCEL_HOST;
}

function getBackendApiBaseUrl() {
    // An explicit config wins — including an empty string, which means "call the
    // same origin". index.html normally sets this global.
    if (typeof window.BACKEND_API_BASE_URL === 'string') {
        return trimTrailingSlash(window.BACKEND_API_BASE_URL);
    }
    // No explicit config: on a Vercel preview/branch deployment prefer the
    // same-origin API so the preview frontend calls its own serverless functions
    // (which match the loaded build) instead of the pinned production backend.
    // Everywhere else (Hostinger, custom domains, the production apex) use the
    // pinned production backend so no local /api deploy is required.
    if (isVercelPreviewHost()) return '';
    return DEFAULT_BACKEND_API_BASE_URL;
}

function getConfiguredApiEndpoint(globalName, apiPath) {
    const configured = String(window[globalName] || '').trim();
    if (configured) return configured;
    const base = getBackendApiBaseUrl();
    return base ? `${base}${apiPath}` : apiPath;
}

function appendQueryParams(endpoint, params) {
    const separator = endpoint.includes('?') ? '&' : '?';
    return `${endpoint}${separator}${params}`;
}

// When the user provides a gene symbol in a five‑token genomic variant input
// (e.g. "7 140453122 BRAF TCCATCGAGATTTCA TCT"), we temporarily store that
// gene here during normalisation so that it can be used later when
// constructing a minimal annotation. Without this hint the code attempts to
// infer a gene symbol from the normalised genomic HGVS string, which may
// incorrectly yield "chr7" or similar. See normalizeVariantInput() below.
let geneHintGlobal = null;
let alterationTypeGlobal = null;
let isGeneOnlyMode = false;
// Set when a protein-level query could only be resolved as far as its codon
// (frameshifts and multi-residue delins do not determine a nucleotide change).
// Carries the residue range so the Variant card can say what was and was not
// resolved. Reset at the start of every lookup.
let codonOnlyResolutionGlobal = null;

// Keep third-party API latency from blocking the UI for long periods.
const API_TIMEOUT_MS = {
    // The Ensembl GRCh37 mirror answers a warm query in well under a second but
    // has been measured taking 40 s+ on a cold VEP query and returning 5xx in
    // bursts. These deadlines are per attempt; fetchWithRetry adds the retries.
    myvariant: 10000,
    recoder: 12000,
    variationServices: 8000,
    // MyVariant's list of the single-base changes at a residue (0.1-0.6 s).
    proteinAlleles: 4000,
    // How long Ensembl's recoder is given before NCBI is asked as well.
    recoderHeadStart: 2500,
    vep: 20000,
    // How long Ensembl's GRCh37 service is given for the consequences of an
    // allele before the archive of it is asked as well (see fetchVepHgvsHg19).
    // Longer than a slow answer takes: the archive's transcripts are older.
    vepArchiveHeadStart: 10000,
    lookup: 4000,
    // How long a result is held for the "(MANE Select)" label. Both sources
    // for it (maneSelectForLabel) are asked as soon as the gene is known, so
    // this is rarely waited out.
    maneLabel: 4000,
    // How long a gene-symbol name waits to learn which transcript is the
    // gene's standard one before falling back to MyVariant's own ranking:
    // Ensembl's MANE record alone for the first part, then ClinVar's naming
    // transcript (via MyVariant) as well.
    maneBeforeClinvar: 3000,
    maneForName: 10000,
    clinvarNaming: 6000,
    // NCBI's list of a gene's MANE transcripts (Select and Plus Clinical). It
    // answers in 0.2-0.6 s; a name waits this long for it, counted from when
    // the question was put, before going on with MANE Select alone.
    clinicalTranscripts: 6000,
    clinicalForName: 2500,
    // ...and how long a finished result is held for it, to say which
    // transcript a name was read on. (Asked at the start; rarely waited out.)
    nameNote: 1500,
    liftover: 4000,
    cosmic: 2500,
    cosmicMeta: 1500,
    tp53: 15000,
    clinvar: 15000,
    civic: 8000,
    // The /api/pubmed function is capped at maxDuration 15 in vercel.json, so
    // waiting longer than that client-side only delays the inevitable error.
    pubmed: 16000,
    fda: 8000,
    bbkb: 8000,
    gnomadV4: 10000,
    clinicalTrials: 20000,
    spliceai: 25000,
    // The AI review waits on a language model. The server gives the model 290 s
    // and answers by 300 s at the latest (TIMING in api/ai-review.js,
    // maxDuration in vercel.json), so the page waits a little longer than that:
    // what reaches the reader is then the server's own answer or its own error.
    // This was 60 s, which gave up on every review that needed longer while the
    // server went on working on it.
    aiReview: 330000,
    // "Copy prompt" calls no model: it waits only for the assembled prompt.
    aiReviewPrompt: 60000,
    cbioportal: 15000,
    // One request of the all-studies search: up to ~20,000 mutation rows
    // (CBIOPORTAL_ALL_STUDIES), which cBioPortal takes a few seconds to start
    // answering.
    cbioportalAllStudies: 30000,
    clingen: 10000,
    dgidb: 12000,
    openFda: 12000,
    ensemblSequence: 8000,
    // How long Ensembl's sequence service is given before UCSC's copy of the
    // assembly is asked as well (it normally answers in well under a second).
    referenceHeadStart: 1500,
    // The identity checks read a few dozen bases and normally get them in well
    // under a second. They sit in front of the result, so a hung Ensembl must
    // not hold it for long: past this they report "not checked" and step aside.
    identityReference: 5000,
    // VEP asked while the rest of the result is ready to show (the recoder gave
    // no transcripts to pair): it gets this long from when it was asked.
    vepUnprompted: 8000,
    // The same allele's other MyVariant records (a short reference read and one
    // batch request, normally under a second). They add to a result that is
    // already complete, so it is not held for them longer than this.
    siblingRecords: 6000,
    ensemblLookup: 10000
};

// `promise`, unless it takes longer than `ms`: then reject with `message`. The
// request is left running — its answer may still be wanted by something that
// can wait — and a late failure is swallowed rather than left unhandled.
function settledWithin(promise, ms, message) {
    let timer;
    const deadline = new Promise((_, reject) => {
        timer = setTimeout(() => {
            const err = new Error(message);
            err.timedOut = true;
            reject(err);
        }, ms);
    });
    promise.catch(() => {});
    return Promise.race([promise, deadline]).finally(() => clearTimeout(timer));
}

/*
 * One answer wanted, and two sources that can give it. `first` has been asked
 * already: a promise of its answer, or of null where it has none to give (it
 * is down). `askSecond` asks the other, and promises the same. The second is
 * asked when the first has failed, or has not answered after `headStartMs`,
 * and the first of the two to give an answer is taken.
 *
 * Resolves { answer, second } — `second` true when the answer is the second
 * source's; `answer` null when neither has one. Rejects if `first` does: that
 * is the first source refusing the question, which the second is not asked to
 * overrule.
 */
async function answerFromEither(first, askSecond, headStartMs) {
    const pending = Symbol('pending');
    let headStart;
    const early = await Promise.race([
        first,
        new Promise((resolve) => { headStart = setTimeout(() => resolve(pending), headStartMs); })
    ]).finally(() => clearTimeout(headStart));
    if (early !== pending && early != null) return { answer: early, second: false };
    const second = askSecond();
    // The first has already failed: the second's answer is all there can be.
    if (early !== pending) {
        const answer = await second;
        return { answer: answer == null ? null : answer, second: answer != null };
    }
    // The first is still working: whichever of the two has an answer first.
    return new Promise((resolve, reject) => {
        let left = 2;
        const from = isSecond => (value) => {
            left -= 1;
            if (value != null) resolve({ answer: value, second: isSecond });
            else if (left === 0) resolve({ answer: null, second: false });
        };
        first.then(from(false), reject);
        second.then(from(true), reject);
    });
}

async function fetchWithTimeout(url, options = {}, timeoutMs = 6000) {
    const controller = new AbortController();
    const timeoutId = setTimeout(() => controller.abort(), timeoutMs);
    try {
        return await fetch(url, { ...options, signal: controller.signal });
    } catch (err) {
        if (err && err.name === 'AbortError') {
            throw new Error(`Request timed out after ${timeoutMs}ms`);
        }
        throw err;
    } finally {
        clearTimeout(timeoutId);
    }
}

// Turn a thrown fetch/HTTP error into a short phrase fit for the progress panel
// and for user-facing error text: "HTTP 503", "timed out", "network error".
function describeUpstreamFailure(err) {
    if (!err) return 'failed';
    if (err.status) return `HTTP ${err.status}`;
    const msg = String(err.message || err);
    if (/timed out after/i.test(msg)) return 'timed out';
    if (/Failed to fetch|NetworkError|network error|load failed/i.test(msg)) return 'network error';
    const m = msg.match(/\((\d{3})\)/);
    if (m) return `HTTP ${m[1]}`;
    return msg.length > 60 ? `${msg.slice(0, 57)}…` : msg;
}

/*
 * A nomenclature service that answers 400 has read the name and rejected it:
 * that is a statement about the input, not a failure to answer. The common
 * one is a substitution naming a reference base that is not there —
 *
 *   Ensembl: Reference allele extracted from NM_000314.8:89711894-89711894 (A)
 *            does not match reference allele given by HGVS notation … (T)
 *   NCBI:    The submitted reference allele (T) does not agree with the
 *            actual reference sequence (A).
 *
 * — which used to be reported as "Ensembl failed. Please retry in a moment."
 * Returns { actual, stated } for that case, null for anything else.
 */
function referenceBaseRejection(err) {
    if (!err || err.status !== 400) return null;
    const text = String(err.message || '');
    let m = text.match(/Reference allele extracted from \S+ \(([ACGTN-]+)\) does not match reference allele given by HGVS notation .*?\(([ACGTN-]+)\)/i);
    if (m) return { actual: m[1].toUpperCase(), stated: m[2].toUpperCase() };
    m = text.match(/submitted reference allele \(([ACGTN-]+)\) does not agree with the actual reference sequence \(([ACGTN-]+)\)/i);
    return m ? { actual: m[2].toUpperCase(), stated: m[1].toUpperCase() } : null;
}

// The other thing a nomenclature service says about a name it has read: that
// it does not have that VERSION of the transcript. GRCh37's annotation is
// frozen and RefSeq is not — "NM_000077.6" (CDKN2A's current record) answers
//   Unable to parse HGVS notation …: Could not get a Transcript object for 'NM_000077.6'
// while NM_000077.5 and a bare NM_000077 resolve. Returns the versioned
// accession, '' for any other failure.
function unknownTranscriptVersion(err) {
    if (!err || err.status !== 400) return '';
    const m = String(err.message || '').match(/Could not get a Transcript object for '(N[MR]_\d+\.\d+)'/);
    return m ? m[1] : '';
}

/*
 * Any other name a nomenclature service has read and refused (HTTP 400): what
 * it says is wrong with it, in its own words, without the name repeated in
 * front. null when the error is not a refusal; '' when it is one and gives no
 * reason. Ensembl's, for the recoder and for VEP alike:
 *
 *   Unable to parse HGVS notation '12:g.25398280_25398285insCCA': Start
 *     (25398285) must be less than or equal to end+1 (25398281)
 *   variant skipped (12:g.25398280insCCA): Alleles look like an insertion
 *     (-/CCA) but coordinates are not start = end + 1 (START=…, END=…) for
 *     variant (12:g.25398280insCCA)
 *   Unable to parse HGVS notation 'NM_004985.5:c.99999A>T':  : Unable to map
 *     the cDNA coordinates 99999-99999 to genomic coordinates for Transcript …
 *   Unable to parse HGVS notation '99:g.100A>T'
 *
 * Every one of these ended in "Lookup could not complete: … failed. Please
 * retry in a moment." — for a name no second try will make readable.
 */
function nomenclatureRefusal(err) {
    if (!err || err.status !== 400) return null;
    const text = String(err.message || '');
    // The service's answer follows the status: {"error": "…"}.
    let said = '';
    const json = text.indexOf('{');
    if (json !== -1) {
        try {
            const body = JSON.parse(text.slice(json));
            said = typeof body.error === 'string' ? body.error : '';
        } catch {
            said = '';
        }
    }
    said = said
        .replace(/^Unable to parse HGVS notation\s+'[^']*'(?:\s*:)*\s*/i, '')
        .replace(/^variant skipped\s+\([^)]*\)(?:\s*:)*\s*/i, '')
        .replace(/\s+for variant\s+\([^)]*\)\s*$/i, '')
        .replace(/\s+/g, ' ')
        .trim();
    return said.length > 200 ? `${said.slice(0, 199)}…` : said;
}

// The gene symbol or accession Ensembl says it does not have, from its refusal
// (nomenclatureRefusal's `reason`); '' where the refusal is about anything else.
function nameUnknownToEnsembl(reason) {
    return (String(reason || '').match(/^Could not get a Transcript object for '([^']+)'$/) || [])[1] || '';
}

/*
 * The error for a name that was refused: that it is the name, what the service
 * said, and — for the commonest case, an insertion that does not name two
 * neighbouring positions — how such a change is written. `reason` is
 * nomenclatureRefusal's. `knownAs`: the genes NCBI says a name Ensembl does not
 * have is another name for (clinicalTranscriptsFromReport), where it was asked
 * and said — an older symbol is then answered with the one to enter.
 */
function refusedNameError(query, reason, knownAs = null) {
    const quoted = reason ? ` (Ensembl: "${reason}")` : '';
    const desc = parseGenomicHgvs(query);
    if (desc && desc.type === 'ins' && desc.altSeq && desc.end !== desc.start + 1 && desc.end >= desc.start) {
        const between = desc.end - desc.start - 1;
        const insertion = `${desc.chrom}:g.${desc.start}_${desc.start + 1}ins${desc.altSeq}`;
        return new Error(
            `${query} is not a readable insertion: an insertion is written between two neighbouring positions, and `
            + (between < 0 ? 'this names one' : `these have ${between} base${between === 1 ? '' : 's'} between them`)
            + `. To insert ${desc.altSeq} after ${desc.start}, write ${insertion}`
            + (between > 0
                ? `; if the base${between === 1 ? '' : 's'} in between ${between === 1 ? 'is' : 'are'} replaced, write a deletion-insertion: `
                    + `${desc.chrom}:g.${between === 1 ? desc.start + 1 : `${desc.start + 1}_${desc.end - 1}`}delins${desc.altSeq}`
                : '')
            + `.${quoted}`
        );
    }
    // A gene symbol or an accession Ensembl's GRCh37 annotation does not have
    // (a mistyped symbol; an older name for the gene, as KRAS2 is for KRAS).
    const unknown = nameUnknownToEnsembl(reason);
    if (unknown) {
        const genes = [].concat(knownAs || []).map(symbol => String(symbol || ''))
            .filter(symbol => symbol && symbol.toUpperCase() !== unknown.toUpperCase()).slice(0, 4);
        // ("KRAS2:c.35G>A" with the gene's symbol where the older name is.)
        const renamed = genes.length === 1 && query.toUpperCase().startsWith(`${unknown.toUpperCase()}:`)
            ? `${genes[0]}${query.slice(unknown.length)}` : '';
        return new Error(
            `${query} could not be read as a variant: Ensembl has no gene or transcript named ${unknown} on GRCh37. `
            + 'That is an answer about the name, not an outage, and a second try will give the same one. '
            + (genes.length
                ? `NCBI lists ${unknown} as another name for ${genes.length > 1 ? `${genes.slice(0, -1).join(', ')} and ${genes[genes.length - 1]}` : genes[0]}: `
                    + `a gene has to be given by its current symbol${renamed ? ` — enter ${renamed}` : ''}.`
                : 'Check the symbol or accession — a gene has to be given by its current symbol.')
        );
    }
    return new Error(
        `${query} could not be read as a variant: Ensembl refuses the name${reason ? ` — "${reason}"` : ''}. `
        + 'That is an answer about the name, not an outage, and a second try will give the same one. '
        + 'Check the gene symbol or accession, the positions and the bases.'
    );
}

// RefSeq transcripts on which the substitution `change` ("c.512T>G") names the
// right reference base, judged from MyVariant's records of OTHER changes at the
// same position ("NM_001304717.5:c.512T>C" shows c.512 is T there). Used only
// to suggest how a name might have been meant; `except` is left out.
function transcriptsWithReferenceBase(hits, change, except = '') {
    const m = String(change || '').match(/^(c\.[*-]?\d+(?:[+-]\d+)?[ACGT])>[ACGT]$/i);
    if (!m) return [];
    const stem = m[1].toLowerCase();
    const bare = accession => String(accession || '').replace(/\.\d+$/, '').toUpperCase();
    const excluded = new Set([].concat(except || []).map(bare));
    const found = new Map();
    for (const hit of hits || []) {
        const values = [].concat(hit?.clinvar?.hgvs?.coding || []);
        for (const ann of [].concat(hit?.snpeff?.ann || [])) {
            if (ann?.feature_id && ann?.hgvs_c) values.push(`${ann.feature_id}:${ann.hgvs_c}`);
        }
        for (const value of values) {
            const { transcript, change: other } = splitTranscriptHgvs(value);
            if (!/^NM_\d+/i.test(transcript) || excluded.has(bare(transcript))) continue;
            if (!String(other).toLowerCase().startsWith(`${stem}>`)) continue;
            // Keep the newest version seen of each transcript.
            const version = Number((transcript.match(/\.(\d+)$/) || [])[1] || 0);
            const known = found.get(bare(transcript));
            if (!known || version > known.version) found.set(bare(transcript), { accession: transcript, version });
        }
    }
    // Oldest accession first: where a gene's variants were long counted on one
    // transcript, it is the low-numbered one (MECP2's NM_004992, not
    // NM_001316337) — and the list is cut short when it is shown.
    const number = accession => Number((accession.match(/^NM_0*(\d+)/i) || [])[1] || Infinity);
    return Array.from(found.values()).map(entry => entry.accession).sort((a, b) => number(a) - number(b));
}

/*
 * Build the error shown when a lookup resolves to nothing.
 *
 * The old message was a single fixed string — "Variant not found. Please verify
 * the genomic coordinate and reference allele." — printed no matter the cause.
 * A GRCh37 Ensembl outage, a MyVariant timeout and a genuinely nonexistent
 * variant all rendered as "your coordinate is wrong", which sends users to
 * re-check input that was never the problem. Distinguish the two cases using
 * the source health the progress panel recorded.
 */
function buildLookupFailureError() {
    const failed = LookupProgress.failedSources();
    if (LookupProgress.sawUpstreamOutage()) {
        const err = new Error(
            `Lookup could not complete: ${failed.join(', ')} did not respond. `
            + 'This is an upstream outage, not necessarily a problem with your variant — please retry in a moment.'
        );
        err.upstreamOutage = true;
        return err;
    }
    if (failed.length) {
        return new Error(
            `Lookup could not complete: ${failed.join(', ')} failed. Please retry in a moment.`
        );
    }
    return new Error(
        'No annotation found for this variant. The coordinate resolved, but none of the '
        + 'annotation sources hold a record for it — check the reference allele and that the '
        + 'position is GRCh37/hg19, which is the build this tool uses.'
    );
}

// Collapse a comma-separated symbol list to its unique members, preserving order.
function dedupeSymbolList(value) {
    const seen = new Set();
    return String(value || '')
        .split(',')
        .map((t) => t.trim())
        .filter((t) => t && !seen.has(t.toUpperCase()) && seen.add(t.toUpperCase()))
        .join(', ');
}

// HTTP statuses that mean "the server is unwell", not "your request is wrong".
// 429 is included because Ensembl rate-limits bursts and expects a retry.
const RETRYABLE_HTTP_STATUS = new Set([408, 425, 429, 500, 502, 503, 504]);

// True when a thrown fetch error is a transport-level failure (DNS, reset,
// TLS, our own AbortController timeout) rather than a rejected response.
function isRetryableFetchError(err) {
    const msg = String((err && err.message) || err || '');
    return /timed out after|Failed to fetch|NetworkError|network error|load failed|ECONNRESET|terminated/i.test(msg);
}

/*
 * fetchWithTimeout plus bounded retries with exponential backoff and jitter.
 *
 * The public annotation APIs this app depends on — grch37.rest.ensembl.org
 * above all — intermittently return 500/503 and occasionally take tens of
 * seconds to answer a cold query. A single attempt behind a 6-7 s deadline
 * turns those blips into "variant not found", which is both wrong and
 * unactionable. Retrying transport errors and 5xx costs a few seconds in the
 * bad case and rescues the lookup outright in the common one.
 *
 * `onAttempt` reports each attempt to the progress panel so a slow lookup
 * shows what it is waiting on instead of sitting on a frozen status line.
 * The final failure is re-thrown with `.retryable` set, which lets the caller
 * tell "the service is down" apart from "this variant does not exist".
 *
 * Built through a factory so the retry loop can be exercised with an injected
 * fetch — no network, no AbortController — by tests/fetch-retry.test.js.
 */
function makeFetchWithRetry(fetchImpl) {
    return async function fetchWithRetry(url, options = {}, timeoutMs = 6000, retryOpts = {}) {
        const attempts = Math.max(1, retryOpts.attempts ?? 3);
        const baseDelayMs = retryOpts.baseDelayMs ?? 400;
        const onAttempt = typeof retryOpts.onAttempt === 'function' ? retryOpts.onAttempt : null;
        // `shouldStop` lets a caller that no longer needs the answer (another
        // source gave it first) call off the attempts still to come: one more
        // try would only add load to a service that is already struggling.
        const shouldStop = typeof retryOpts.shouldStop === 'function' ? retryOpts.shouldStop : null;
        let lastErr = null;
        for (let attempt = 1; attempt <= attempts; attempt++) {
            if (attempt > 1 && shouldStop && shouldStop()) break;
            if (onAttempt) onAttempt({ attempt, attempts });
            try {
                const res = await fetchImpl(url, options, timeoutMs);
                if (RETRYABLE_HTTP_STATUS.has(res.status) && attempt < attempts) {
                    lastErr = new Error(`Upstream returned ${res.status}`);
                    lastErr.retryable = true;
                    lastErr.status = res.status;
                } else {
                    return res;
                }
            } catch (err) {
                if (!isRetryableFetchError(err) || attempt === attempts) {
                    if (isRetryableFetchError(err)) err.retryable = true;
                    throw err;
                }
                lastErr = err;
                lastErr.retryable = true;
            }
            // Exponential backoff with jitter so simultaneous cards do not retry in lockstep.
            const delay = baseDelayMs * Math.pow(2, attempt - 1) * (0.7 + Math.random() * 0.6);
            await new Promise((resolve) => setTimeout(resolve, delay));
        }
        throw lastErr || new Error('Request failed');
    };
}
const fetchWithRetry = makeFetchWithRetry(fetchWithTimeout);

/*
 * ── Lookup progress panel ───────────────────────────────────────────────────
 *
 * The lookup used to communicate through a single mutable line of text
 * ("Processing…", "Converting variant…"), which hid two things that matter:
 * what the tool actually resolved the input to, and which upstream source
 * failed when nothing came back. A variant that is missing from MyVariant.info
 * looked exactly like an Ensembl outage, and both looked like a typo.
 *
 * LookupProgress renders a compact pipeline instead: the resolved nomenclature
 * up top, then one row per stage with its state, timing and retry count. It
 * also records source health so the final error message can say "Ensembl is
 * returning 503" rather than blaming the user's coordinate.
 */
const LookupProgress = (() => {
    const STEP_LABELS = {
        parse: 'Parse input',
        liftover: 'Map GRCh38 → GRCh37 · Ensembl',
        recoder: 'Resolve nomenclature · Ensembl',
        identity: 'Confirm allele · GRCh37 reference',
        myvariant: 'Annotations · MyVariant.info',
        clinvarName: 'Other names · ClinVar',
        vep: 'Consequences · Ensembl VEP',
        evidence: 'Clinical evidence sources'
    };
    const STATE_ICON = { pending: '○', running: '◐', ok: '●', empty: '◍', warn: '▲', fail: '✕' };

    let root = null;
    let stepsEl = null;
    let headerEl = null;
    let bodyEl = null;
    let resolvedEl = null;
    const steps = new Map();
    let startedAt = 0;
    // Frozen at finish() so re-rendering the header (e.g. on collapse) reports
    // how long the lookup took, not how long ago it happened.
    let finishedAt = 0;
    let active = false;
    let collapsed = false;
    // Kept so the collapsed header can still name what was resolved.
    let lastResolved = null;
    let lastHeader = { state: 'running', text: 'Looking up variant…' };

    function ensureDom() {
        if (root && document.body.contains(root)) return;
        const status = document.getElementById('status');
        if (!status || !status.parentNode) return;
        root = document.createElement('section');
        root.id = 'lookupProgress';
        root.className = 'lookup-progress hidden';
        root.setAttribute('aria-live', 'polite');

        // A button, not a div: the header is the collapse control, so it has to
        // be reachable by keyboard and announce its expanded state.
        headerEl = document.createElement('button');
        headerEl.type = 'button';
        headerEl.className = 'lp-header';
        headerEl.setAttribute('aria-controls', 'lookupProgressBody');
        headerEl.addEventListener('click', () => setCollapsed(!collapsed));
        root.appendChild(headerEl);

        bodyEl = document.createElement('div');
        bodyEl.className = 'lp-body';
        bodyEl.id = 'lookupProgressBody';
        root.appendChild(bodyEl);

        resolvedEl = document.createElement('div');
        resolvedEl.className = 'lp-resolved hidden';
        bodyEl.appendChild(resolvedEl);

        stepsEl = document.createElement('ol');
        stepsEl.className = 'lp-steps';
        bodyEl.appendChild(stepsEl);

        status.parentNode.insertBefore(root, status);
    }

    function setCollapsed(next) {
        collapsed = Boolean(next);
        if (!root) return;
        root.classList.toggle('lp-collapsed', collapsed);
        if (bodyEl) bodyEl.classList.toggle('hidden', collapsed);
        renderHeader(lastHeader.state, lastHeader.text);
    }

    // One-line stand-in for the panel body while collapsed: what was resolved,
    // and how many sources answered.
    function collapsedSummary() {
        const parts = [];
        if (lastResolved) {
            const primary = lastResolved.genomic || lastResolved.cdna || lastResolved.protein;
            if (primary) parts.push(primary);
            else if (lastResolved.gene) parts.push(lastResolved.gene);
        }
        const checked = steps.size;
        if (checked) parts.push(`${checked} source${checked === 1 ? '' : 's'} checked`);
        return parts.join(' · ');
    }

    function renderHeader(state, text) {
        if (!headerEl) return;
        lastHeader = { state, text };
        headerEl.className = `lp-header lp-${state}`;
        headerEl.setAttribute('aria-expanded', String(!collapsed));
        headerEl.textContent = '';

        const dot = document.createElement('span');
        dot.className = 'lp-spinner';
        dot.setAttribute('aria-hidden', 'true');
        const label = document.createElement('span');
        label.className = 'lp-header-text';
        label.textContent = text;
        headerEl.appendChild(dot);
        headerEl.appendChild(label);

        // Collapsed, the header is the whole panel, so it carries the summary.
        if (collapsed) {
            const summary = collapsedSummary();
            if (summary) {
                const sum = document.createElement('span');
                sum.className = 'lp-summary';
                sum.textContent = summary;
                headerEl.appendChild(sum);
            }
        }

        if (startedAt) {
            const t = document.createElement('span');
            t.className = 'lp-elapsed';
            t.textContent = `${(((finishedAt || Date.now()) - startedAt) / 1000).toFixed(1)}s`;
            headerEl.appendChild(t);
        }

        const chevron = document.createElement('span');
        chevron.className = 'lp-chevron';
        chevron.setAttribute('aria-hidden', 'true');
        chevron.textContent = collapsed ? '▸' : '▾';
        headerEl.appendChild(chevron);
    }

    function renderStep(key) {
        const step = steps.get(key);
        if (!step || !stepsEl) return;
        let li = stepsEl.querySelector(`[data-step="${key}"]`);
        if (!li) {
            li = document.createElement('li');
            li.className = 'lp-step';
            li.dataset.step = key;
            stepsEl.appendChild(li);
        }
        li.className = `lp-step lp-${step.state}`;
        li.textContent = '';

        const icon = document.createElement('span');
        icon.className = 'lp-icon';
        icon.setAttribute('aria-hidden', 'true');
        icon.textContent = STATE_ICON[step.state] || STATE_ICON.pending;

        const name = document.createElement('span');
        name.className = 'lp-name';
        name.textContent = STEP_LABELS[key] || key;

        const detail = document.createElement('span');
        detail.className = 'lp-detail';
        let detailText = step.detail || '';
        if (step.state === 'running' && step.attempt > 1) {
            detailText = `retry ${step.attempt} of ${step.attempts}…`;
        }
        detail.textContent = detailText;

        const timing = document.createElement('span');
        timing.className = 'lp-timing';
        if (step.startedAt) {
            const endedAt = step.endedAt || Date.now();
            timing.textContent = `${((endedAt - step.startedAt) / 1000).toFixed(1)}s`;
        }

        li.appendChild(icon);
        li.appendChild(name);
        li.appendChild(detail);
        li.appendChild(timing);
    }

    return {
        start() {
            ensureDom();
            steps.clear();
            startedAt = Date.now();
            finishedAt = 0;
            active = true;
            lastResolved = null;
            if (!root) return;
            if (stepsEl) stepsEl.textContent = '';
            if (resolvedEl) { resolvedEl.textContent = ''; resolvedEl.classList.add('hidden'); }
            root.classList.remove('hidden');
            // A new lookup always starts expanded, whatever the last one left behind.
            setCollapsed(false);
            renderHeader('running', 'Looking up variant…');
        },
        // state: running | ok | empty | warn | fail
        step(key, state, detail) {
            if (!active) return;
            ensureDom();
            const prev = steps.get(key) || {};
            steps.set(key, {
                state,
                detail: detail || '',
                attempt: prev.attempt || 1,
                attempts: prev.attempts || 1,
                // Keep the original start so the timing shown spans every retry.
                startedAt: prev.startedAt || Date.now(),
                endedAt: state === 'running' ? null : Date.now(),
                upstream: prev.upstream || false
            });
            renderStep(key);
        },
        // Do not overwrite a recorded failure with a softer state: a helper that
        // swallows its own error and returns an empty list must not be reported
        // as "no data" when the real answer is "the service is down".
        stepUnlessFailed(key, state, detail) {
            const prev = steps.get(key);
            if (prev && prev.state === 'fail') return;
            this.step(key, state, detail);
        },
        stateOf(key) {
            const step = steps.get(key);
            return step ? step.state : null;
        },
        // Add to what a step already says, keeping its timing — and its state,
        // unless the note is one that changes it.
        note(key, text, state) {
            const step = steps.get(key);
            if (!active || !step || !text) return;
            if (state) step.state = state;
            step.detail = step.detail ? `${step.detail} · ${text}` : text;
            steps.set(key, step);
            renderStep(key);
        },
        attempt(key, attempt, attempts) {
            if (!active) return;
            const prev = steps.get(key);
            if (!prev) return;
            prev.attempt = attempt;
            prev.attempts = attempts;
            steps.set(key, prev);
            renderStep(key);
        },
        // Show what the tool actually resolved the raw input to.
        resolved({ input, genomic, cdna, protein, gene, consequence, assembly }) {
            if (!active) return;
            ensureDom();
            lastResolved = { genomic, cdna, protein, gene };
            if (!resolvedEl) return;
            resolvedEl.textContent = '';
            const rows = [
                ['You entered', input],
                ['Gene', gene],
                [`Genomic (${assembly || 'GRCh37'})`, genomic],
                ['Coding', cdna],
                ['Protein', protein],
                ['Effect', consequence]
            ].filter(([, v]) => v);
            if (!rows.length) return;
            for (const [label, value] of rows) {
                const row = document.createElement('div');
                row.className = 'lp-resolved-row';
                const k = document.createElement('span');
                k.className = 'lp-key';
                k.textContent = label;
                const v = document.createElement('span');
                v.className = 'lp-value';
                v.textContent = value;
                row.appendChild(k);
                row.appendChild(v);
                resolvedEl.appendChild(row);
            }
            resolvedEl.classList.remove('hidden');
        },
        finish(state, text) {
            if (!active) return;
            finishedAt = Date.now();
            for (const [key, step] of steps.entries()) {
                if (step.state === 'running') {
                    step.state = state === 'fail' ? 'fail' : 'warn';
                    step.endedAt = Date.now();
                    steps.set(key, step);
                    renderStep(key);
                }
            }
            // On success the variant summary below is what the user came for, so
            // fold the panel down to one line and let them reopen it. A failed or
            // degraded lookup stays open: the per-source detail *is* the answer.
            setCollapsed(state === 'ok');
            renderHeader(state, text);
            active = false;
        },
        hide() {
            active = false;
            if (root) root.classList.add('hidden');
        },
        // Which upstream sources failed outright (as opposed to returning no data).
        failedSources() {
            const out = [];
            for (const [key, step] of steps.entries()) {
                if (step.state === 'fail') out.push(STEP_LABELS[key] || key);
            }
            return out;
        },
        sawUpstreamOutage() {
            for (const step of steps.values()) {
                if (step.state === 'fail' && step.upstream) return true;
            }
            return false;
        },
        markUpstreamOutage(key) {
            const step = steps.get(key);
            if (step) { step.upstream = true; steps.set(key, step); }
        }
    };
})();

// Chromosome-like placeholders (e.g. "CHR12") can appear in fallback annotations
// and are not useful for user-facing search links.
function isChromosomeLikeGeneSymbol(symbol) {
    if (!symbol) return false;
    const s = String(symbol).trim().toUpperCase();
    return /^CHR(?:[0-9]+|X|Y|M|MT)$/.test(s);
}

// Determine whether the variant string is already in genomic (g.) format.
const isGenomicVariant = (variant) => {
    // Accept patterns like 'chr7:g.123456A>T' or 'NC_000007.13:g.123456A>T'.
    return /:g\./i.test(variant);
};


// Parse a genomic HGVS string into a structural descriptor.
//
// Covers every g. form the app can produce or receive, not just substitutions:
//   chr7:g.140453136A>T            → { type: 'sub',    start: 140453136, end: 140453136 }
//   chr16:g.2122948A>-             → { type: 'del',    start: 2122948,   end: 2122948   }
//   chr16:g.2122948_2122950del     → { type: 'del',    start: 2122948,   end: 2122950   }
//   chr16:g.2122948_2122950delAAT  → { type: 'del', refSeq: 'AAT' }
//   chr7:g.55242465_55242479del    → { type: 'del' }
//   chr2:g.29443695_29443696dup    → { type: 'dup' }
//   chr4:g.55593603_55593604insTT  → { type: 'ins' }
//   chr7:g.140453136_140453137delinsAA → { type: 'delins', altSeq: 'AA' }
//   chr3:g.10183694_10183700inv    → { type: 'inv' }
//
// Returns null when the string is not a recognisable genomic HGVS descriptor.
// `refSeq`/`altSeq` are only populated when the notation spells the bases out;
// callers that need the actual alleles fill the gaps from a reference sequence
// (see resolveVcfAlleles) rather than assuming they are present.
function parseGenomicHgvs(gVariant) {
    if (!gVariant) return null;
    const m = String(gVariant).trim().match(/^chr([0-9XYMT]+):g\.(\d+)(?:_(\d+))?(.*)$/i);
    if (!m) return null;
    const chrom = `chr${m[1].toUpperCase()}`;
    const start = Number(m[2]);
    const explicitEnd = m[3] ? Number(m[3]) : null;
    const suffix = m[4].trim();
    const mk = (type, end, refSeq, altSeq) => ({
        chrom,
        start,
        end: Number.isFinite(end) ? end : start,
        type,
        refSeq: refSeq || null,
        altSeq: altSeq || null
    });

    // A bare span with no event ("chr16:g.2136834_2136836") is a region, not a
    // variant. Protein-only queries that cannot be resolved to a nucleotide change
    // are represented this way so position-based cards still work while the
    // allele-dependent ones correctly stay empty.
    if (suffix === '') return mk('region', explicitEnd ?? start, null, null);

    // Substitution — including the "REF>-" / "->ALT" forms that the SPDI converter
    // emits for single-base deletions and insertions.
    let s = suffix.match(/^([A-Za-z-]+)>([A-Za-z-]+)$/);
    if (s) {
        const ref = s[1].toUpperCase();
        const alt = s[2].toUpperCase();
        if (ref === '-' && alt !== '-') return mk('ins', start, null, alt);
        if (alt === '-' && ref !== '-') return mk('del', start + ref.length - 1, ref, null);
        if (ref === '-' || alt === '-') return null;
        return mk(ref.length === 1 && alt.length === 1 ? 'sub' : 'delins', explicitEnd ?? (start + ref.length - 1), ref, alt);
    }
    // delins — must be tested before plain "del" so "delinsAA" is not read as a deletion.
    s = suffix.match(/^del([A-Za-z]*)ins([A-Za-z]+)$/i);
    if (s) return mk('delins', explicitEnd ?? start, s[1] ? s[1].toUpperCase() : null, s[2].toUpperCase());
    s = suffix.match(/^del([A-Za-z]*)$/i);
    if (s) return mk('del', explicitEnd ?? start, s[1] ? s[1].toUpperCase() : null, null);
    s = suffix.match(/^dup([A-Za-z]*)$/i);
    if (s) return mk('dup', explicitEnd ?? start, s[1] ? s[1].toUpperCase() : null, null);
    s = suffix.match(/^ins([A-Za-z]+)$/i);
    if (s) return mk('ins', explicitEnd ?? start, null, s[1].toUpperCase());
    s = suffix.match(/^inv([A-Za-z]*)$/i);
    if (s) return mk('inv', explicitEnd ?? start, s[1] ? s[1].toUpperCase() : null, null);
    return null;
}

const geneMapRequests = new Map();
const geneMapLabelObservers = new WeakMap();
const ENSEMBL_GRCH37_ARCHIVE = 'https://grch37-archive.rest.ensembl.org';
const GENE_MAP_HOSTS = {
    GRCh37: ['https://grch37.rest.ensembl.org', ENSEMBL_GRCH37_ARCHIVE],
    GRCh38: ['https://rest.ensembl.org']
};
const GENE_MAP_DOMAIN_TYPES = { Pfam: /^PF\d+$/, SMART: /^SM\d+$/, Prosite_profiles: /^PS\d+$/ };
const GENE_MAP_COLORS = ['#3b62a1', '#087e79', '#7456a6', '#a85426', '#516e32', '#466579'];

function geneMapUrl(host, path) {
    return `${host}/${path}${path.includes('?') ? '&' : '?'}content-type=application/json`;
}

function geneMapRequest(host, path) {
    const url = geneMapUrl(host, path);
    if (!geneMapRequests.has(url)) {
        if (geneMapRequests.size >= 96) geneMapRequests.delete(geneMapRequests.keys().next().value);
        const request = fetchWithTimeout(url, { headers: { Accept: 'application/json' } }, API_TIMEOUT_MS.ensemblLookup)
            .then(response => {
                if (!response.ok) throw new Error('Ensembl gene map request failed');
                return response.json();
            }).catch(error => {
                if (geneMapRequests.get(url) === request) geneMapRequests.delete(url);
                throw error;
            });
        geneMapRequests.set(url, request);
    }
    return geneMapRequests.get(url);
}

function geneMapInterval(value) {
    const { start, end } = value || {};
    return Number.isSafeInteger(start) && Number.isSafeInteger(end) && start > 0 && end >= start ? { start, end } : null;
}

function geneMapOverlap(a, b) {
    return a && b ? geneMapInterval({ start: Math.max(a.start, b.start), end: Math.min(a.end, b.end) }) : null;
}

function geneMapTranscript(record, assembly) {
    const bounds = geneMapInterval(record);
    if (!bounds || record.assembly_name !== assembly || !/^ENST\d+$/.test(record.id)
        || ![1, -1].includes(record.strand) || !record.seq_region_name || !Array.isArray(record.Exon)) return null;
    const exons = record.Exon.map(geneMapInterval);
    if (!exons.length || exons.some(exon => !exon || exon.start < bounds.start || exon.end > bounds.end)) return null;
    exons.sort((a, b) => a.start - b.start);
    if (exons.some((exon, index) => index > 0 && exons[index - 1].end >= exon.start)) return null;
    if (record.strand === -1) exons.reverse();
    const translation = record.Translation;
    const protein = /^ENSP\d+$/.test(translation?.id) && Number.isSafeInteger(translation.length) && translation.length > 0
        ? { id: translation.id, version: translation.version, length: translation.length } : null;
    const codingBounds = protein && geneMapInterval(translation);
    const coding = codingBounds ? exons.map(exon => geneMapOverlap(exon, codingBounds)).filter(Boolean) : [];
    return {
        ...bounds, assembly, exons, coding, protein, strand: record.strand,
        id: record.id, version: record.version, chrom: record.seq_region_name
    };
}

async function lookupGeneMapTranscript(host, assembly, accession) {
    const match = /^(ENST\d+)(?:\.(\d+))?$/.exec(accession || '');
    if (!match) return null;
    const record = await geneMapRequest(host, `lookup/id/${match[1]}?expand=1`);
    const transcript = geneMapTranscript(record, assembly);
    return transcript?.id === match[1] && (!match[2] || Number(match[2]) === transcript.version) ? transcript : null;
}

async function loadGeneMapTranscript(gene, assembly, selected) {
    const genePath = `lookup/symbol/homo_sapiens/${encodeURIComponent(gene)}`;
    for (const host of GENE_MAP_HOSTS[assembly]) {
        try {
            const chosen = await lookupGeneMapTranscript(host, assembly, selected).catch(() => null);
            if (chosen) return { gene, transcript: chosen, canonical: false, host };

            // The GRCh37 archive flags the canonical transcript in the expanded gene record.
            const archive = host === ENSEMBL_GRCH37_ARCHIVE;
            const record = await geneMapRequest(host, archive ? `${genePath}?expand=1` : genePath);
            if (record?.assembly_name !== assembly) continue;
            const transcript = archive
                ? geneMapTranscript(record.Transcript?.find(item => item.is_canonical === 1), assembly)
                : await lookupGeneMapTranscript(host, assembly, record.canonical_transcript);
            if (transcript) return { gene: record.display_name || gene, transcript, canonical: true, host };
        } catch {
            // Try the next host for this assembly when a request fails.
        }
    }
    return null;
}

function geneMapVariantLocus(transcript, genomic) {
    const chrom = name => String(name || '').replace(/^chr/i, '').toUpperCase().replace(/^M$/, 'MT');
    return genomic && chrom(genomic.chrom) === chrom(transcript.chrom) ? geneMapOverlap(transcript, genomic) : null;
}

function geneMapTranslatedLength({ protein, coding }) {
    if (!protein) return null;
    const codingLength = coding.reduce((length, exon) => length + exon.end - exon.start + 1, 0);
    const translatedLength = protein.length * 3;
    // Expanded Ensembl transcripts put the translation on genomic coordinates.
    // Project only complete CDS spans, allowing a terminal stop codon.
    return codingLength === translatedLength || codingLength === translatedLength + 3 ? translatedLength : null;
}

function geneMapProteinSpan(transcript, genomic) {
    const { protein, coding, strand } = transcript;
    const translatedLength = geneMapTranslatedLength(transcript);
    if (!translatedLength || !geneMapVariantLocus(transcript, genomic)) return null;
    if (genomic.type === 'ins' && !coding.some(exon => exon.start <= genomic.start && exon.end >= genomic.end)) return null;
    let before = 0;
    let first = null;
    let last = null;
    for (const exon of coding) {
        const overlap = geneMapOverlap(exon, genomic);
        if (overlap) {
            const left = before + (strand === -1 ? exon.end - overlap.end : overlap.start - exon.start);
            const right = before + (strand === -1 ? exon.end - overlap.start : overlap.end - exon.start);
            if (left < translatedLength) {
                first ??= Math.floor(left / 3) + 1;
                last = Math.min(protein.length, Math.floor(right / 3) + 1);
            }
        }
        before += exon.end - exon.start + 1;
    }
    return first === null ? null : { start: first, end: last };
}

// All positions in one intron map to the same join in the spliced transcript.
// Keep this separate from residue spans, which also drive domain overlap calls.
function geneMapIntronJunction(transcript, genomic) {
    const { coding, exons, strand } = transcript;
    const translatedLength = geneMapTranslatedLength(transcript);
    if (!translatedLength || !geneMapVariantLocus(transcript, genomic)) return null;
    let bases = 0;
    for (let i = 1; i < coding.length; i++) {
        const previous = coding[i - 1];
        bases += previous.end - previous.start + 1;
        if (bases >= translatedLength) break;
        const [left, right] = strand === -1 ? [coding[i], previous] : [previous, coding[i]];
        if (genomic.start <= left.end || genomic.end >= right.start) continue;

        const exon = exons.findIndex(e => geneMapOverlap(e, previous)) + 1;
        const residues = Math.floor(bases / 3);
        const location = bases % 3 === 0 ? `between amino acids ${residues} and ${residues + 1}`
            : `within the codon for amino acid ${residues + 1}`;
        return { fraction: bases / translatedLength, label: `Exons ${exon} and ${exon + 1} join ${location}` };
    }
    return null;
}

function geneMapDomains(features, length) {
    if (!Array.isArray(features)) throw new Error('Unexpected Ensembl domain response');
    const domains = [];
    // Domain signatures from these databases describe discrete protein regions.
    // Prefer Pfam coordinates when sources describe the same InterPro domain.
    for (const [type, pattern] of Object.entries(GENE_MAP_DOMAIN_TYPES)) {
        for (const feature of features) {
            if (feature?.type !== type || !pattern.test(feature.id)) continue;
            const span = geneMapInterval(feature);
            if (!span || span.end > length) continue;
            const interpro = /^IPR\d+$/.test(feature.interpro) ? feature.interpro : '';
            const key = interpro || feature.id;
            if (domains.some(domain => domain.key === key && geneMapOverlap(domain, span))) continue;
            domains.push({ ...span, key, interpro, type, id: feature.id, name: String(feature.description || '').trim() || feature.id });
        }
    }
    const laneEnds = [];
    return domains.sort((a, b) => a.start - b.start || a.end - b.end).map((domain, index) => {
        let lane = laneEnds.findIndex(end => end < domain.start);
        if (lane === -1) lane = laneEnds.length;
        laneEnds[lane] = domain.end;
        return { ...domain, lane, color: GENE_MAP_COLORS[index % GENE_MAP_COLORS.length] };
    });
}

function geneMapGeometry(bounds, span, reverse = false) {
    const length = bounds.end - bounds.start + 1;
    return {
        left: 100 * (reverse ? bounds.end - span.end : span.start - bounds.start) / length,
        width: 100 * (span.end - span.start + 1) / length
    };
}

function layoutGeneMapLabels(plot, labels) {
    if (!labels.length) return;
    labels.sort((a, b) => Number(b.overlapsQuery) - Number(a.overlapsQuery));
    let lastWidth = 0;
    const place = (force = false) => {
        const width = plot.clientWidth;
        if (!plot.isConnected || !width || (!force && width === lastWidth)) return;
        lastWidth = width;
        const gap = 3;
        const rows = [];
        const placements = labels.map(({ anchor, text }) => {
            const labelWidth = text.getBoundingClientRect().width;
            const left = Math.max(0, Math.min(width - labelWidth, width * anchor / 100 - labelWidth / 2));
            const right = left + labelWidth;
            let row = rows.findIndex(boxes => boxes.every(box => right + gap <= box.left || left >= box.right + gap));
            if (row === -1) {
                // Keep dense transcripts compact and put labels at the query first.
                if (rows.length >= 3) return null;
                row = rows.length;
                rows.push([]);
            }
            rows[row].push({ left, right });
            return { left, row };
        });
        plot.style.setProperty('--map-label-rows', rows.length);
        labels.forEach(({ text, guide }, index) => {
            const placement = placements[index];
            text.classList.toggle('gene-map-label-placed', Boolean(placement));
            guide.classList.toggle('gene-map-label-placed', Boolean(placement));
            if (placement) {
                text.style.setProperty('--map-label-left', `${placement.left}px`);
                text.style.setProperty('--map-label-row', placement.row);
                guide.style.setProperty('--map-label-row', placement.row);
            } else {
                // Hidden labels can still widen the page after a resize.
                text.style.removeProperty('--map-label-left');
            }
        });
    };
    place();
    if (typeof ResizeObserver === 'function') {
        const observer = new ResizeObserver(() => requestAnimationFrame(() => place()));
        geneMapLabelObservers.set(plot, observer);
        observer.observe(plot);
    }
    document.fonts?.ready.then(() => place(true));
}

function geneMapDiagram(parent, { bounds, blocks, marker, junction, label, reverse = false, shadeMarker = true }) {
    const plot = document.createElement('div');
    plot.className = 'gene-map-diagram';
    plot.setAttribute('role', 'img');
    plot.setAttribute('aria-label', label);
    plot.style.setProperty('--map-lanes', Math.max(1, ...blocks.map(block => (block.lane || 0) + 1)));
    const trackLabels = [];
    const segment = (className, span) => {
        const element = document.createElement('span');
        element.className = className;
        const { left, width } = geneMapGeometry(bounds, span, reverse);
        element.style.setProperty('--map-left', `${left}%`);
        element.style.setProperty('--map-width', `${width}%`);
        plot.appendChild(element);
        return { element, left, width };
    };
    for (const block of blocks) {
        const { element, left, width } = segment('gene-map-segment', block);
        element.style.setProperty('--map-lane', block.lane || 0);
        if (block.color) element.style.setProperty('--map-color', block.color);
        if (block.name) {
            element.title = block.name;
            const anchor = left + width / 2;
            const overlapsQuery = Boolean(geneMapOverlap(block, marker));
            const text = document.createElement('span');
            text.className = 'gene-map-inline-label';
            text.title = block.name;
            text.textContent = block.inlineLabel || block.name;
            if (overlapsQuery) text.classList.add('gene-map-label-at-query');
            const guide = document.createElement('span');
            guide.className = 'gene-map-label-guide';
            guide.style.setProperty('--map-label-anchor', `${anchor}%`);
            guide.style.setProperty('--map-lane', block.lane || 0);
            if (block.color) guide.style.setProperty('--map-color', block.color);
            plot.append(guide, text);
            trackLabels.push({ anchor, text, guide, overlapsQuery });
        }
    }
    if (marker) {
        if (shadeMarker && marker.end > marker.start) segment('gene-map-affected-span', marker);
        segment('gene-map-pointer', marker);
    } else if (junction) {
        const pointer = document.createElement('span');
        pointer.className = 'gene-map-pointer gene-map-junction';
        pointer.style.left = `${100 * junction.fraction}%`;
        plot.appendChild(pointer);
    }
    parent.appendChild(plot);
    layoutGeneMapLabels(plot, trackLabels);
}

function geneMapAxis(parent, left, right) {
    const axis = document.createElement('div');
    axis.className = 'gene-map-axis';
    for (const edge of [left, right]) {
        const label = document.createElement('span');
        label.textContent = edge;
        axis.appendChild(label);
    }
    parent.appendChild(axis);
}

function geneMapTrack(parent, title, markerText) {
    const track = document.createElement('section');
    track.className = 'gene-map-track';
    const header = document.createElement('h4');
    header.textContent = title;
    track.appendChild(header);
    if (markerText) appendEvidenceText(track, markerText, 'gene-map-position');
    parent.appendChild(track);
    return track;
}

function renderGeneMapExons(parent, transcript, genomic, markerLabel) {
    const marker = geneMapVariantLocus(transcript, genomic);
    const reverse = transcript.strand === -1;
    const number = value => value.toLocaleString('en-US');
    let position = '';
    if (genomic) {
        const range = genomic.start === genomic.end ? number(genomic.start) : `${number(genomic.start)}–${number(genomic.end)}`;
        position = `${markerLabel} · ${genomic.chrom}:${range}${marker ? '' : ' · Outside the mapped transcript'}`;
    }
    const title = `Exons · ${transcript.assembly} chr${transcript.chrom} · ${reverse ? '−' : '+'} strand`;
    const track = geneMapTrack(parent, title, position);
    const hasCoding = transcript.coding.length > 0;
    const left = number(reverse ? transcript.end : transcript.start);
    const right = number(reverse ? transcript.start : transcript.end);
    geneMapDiagram(track, {
        bounds: transcript, reverse, marker, shadeMarker: genomic?.type !== 'ins',
        label: `${transcript.exons.length} exons, 5′ ${left} to 3′ ${right}${position ? `. ${position}` : ''}`,
        blocks: [...transcript.exons.map((exon, index) => ({ ...exon, name: `Exon ${index + 1}`, inlineLabel: String(index + 1) })),
            ...transcript.coding.map(exon => ({ ...exon, color: '#315b8b' }))]
    });
    geneMapAxis(track, `5′ ${left}`, `${right} 3′`);
    if (hasCoding) appendEvidenceText(track, 'Darker blocks show the coding sequence.', 'gene-map-note');
}

function renderGeneMapProtein(track, protein, domains, { marker, junction, position, showVariant }) {
    geneMapDiagram(track, {
        bounds: { start: 1, end: protein.length }, marker, junction, blocks: domains,
        label: `${protein.length} amino acids, ${domains.length} annotated domains${position ? `. ${position}` : ''}`
    });
    geneMapAxis(track, '1 aa', `${protein.length.toLocaleString('en-US')} aa`);
    if (junction) appendEvidenceText(track, 'The dashed line marks the exon junction. It does not predict a protein change.', 'gene-map-note');
    else if (showVariant && !marker) appendEvidenceText(track, 'Protein location unavailable for this variant.', 'gene-map-note');
    if (!domains.length) return;
    const list = document.createElement('ul');
    list.className = 'gene-map-domains';
    for (const domain of domains) {
        const item = document.createElement('li');
        item.style.setProperty('--map-color', domain.color);
        const overlaps = geneMapOverlap(domain, marker);
        if (overlaps) item.classList.add('gene-map-domain-hit');
        const url = domain.interpro ? `https://www.ebi.ac.uk/interpro/entry/interpro/${domain.interpro}/`
            : domain.type === 'Prosite_profiles' ? `https://prosite.expasy.org/${domain.id}`
                : `https://www.ebi.ac.uk/interpro/entry/${domain.type.toLowerCase()}/${domain.id}/`;
        appendEvidenceLink(item, `${domain.name} (${domain.start}–${domain.end} aa)${overlaps ? ' · overlaps query' : ''}`, url);
        list.appendChild(item);
    }
    if (domains.length > 8) appendEvidenceDetails(track, `Annotated domains (${domains.length})`).appendChild(list);
    else track.appendChild(list);
}

async function showGeneMap(panel, { gene, assembly, selected, genomic, markerLabel, unresolved = false }, isCurrentSearch) {
    if (!panel || !/^[A-Za-z0-9][A-Za-z0-9._-]*$/.test(gene || '') || isChromosomeLikeGeneSymbol(gene)) return;
    panel.classList.remove('hidden');
    const heading = document.createElement('h3');
    heading.id = 'geneMapHeading';
    heading.textContent = `${gene} gene map`;
    panel.replaceChildren(heading);
    const status = appendEvidenceText(panel, 'Loading Ensembl transcript…', 'gene-map-note');
    status.setAttribute('role', 'status');
    const model = await loadGeneMapTranscript(gene, assembly, selected).catch(() => null);
    if (!isCurrentSearch()) return;
    if (!model) {
        status.textContent = 'Ensembl transcript map unavailable.';
        return;
    }
    status.remove();
    heading.textContent = `${model.gene} gene map`;
    const { transcript, canonical, host } = model;
    const accession = [transcript.id, transcript.version].filter(Boolean).join('.');
    const webHost = assembly === 'GRCh37' ? 'https://grch37.ensembl.org' : 'https://www.ensembl.org';
    const source = host === ENSEMBL_GRCH37_ARCHIVE ? 'Ensembl GRCh37 archive' : 'Ensembl';
    const metadata = appendEvidenceText(panel, `${canonical ? 'Canonical' : 'Mapped'} transcript · ${source} · `, 'gene-map-note');
    const transcriptUrl = host === ENSEMBL_GRCH37_ARCHIVE
        ? geneMapUrl(host, `lookup/id/${transcript.id}?expand=1`)
        : `${webHost}/Homo_sapiens/Transcript/Summary?t=${transcript.id}`;
    appendEvidenceLink(metadata, accession, transcriptUrl);
    renderGeneMapExons(panel, transcript, genomic, markerLabel);
    if (unresolved) appendEvidenceText(panel, 'Genomic position unresolved for this query.', 'gene-map-note');
    if (!transcript.protein) return;

    const { protein } = transcript;
    const marker = geneMapProteinSpan(transcript, genomic);
    const junction = marker ? null : geneMapIntronJunction(transcript, genomic);
    let position = '';
    if (marker) position = `${markerLabel} · ${marker.start === marker.end ? `residue ${marker.start}` : `residues ${marker.start}–${marker.end}`}`;
    if (junction) position = `Intronic ${genomic.type === 'region' ? 'region' : 'variant'} · ${junction.label}`;
    const track = geneMapTrack(panel, `Protein domains · ${[protein.id, protein.version].filter(Boolean).join('.')}`, position);
    const loading = appendEvidenceText(track, 'Loading Ensembl protein domains…', 'gene-map-note');
    const domains = await geneMapRequest(host, `overlap/translation/${protein.id}?feature=protein_feature`)
        .then(features => geneMapDomains(features, protein.length)).catch(() => null);
    if (!isCurrentSearch()) return;
    loading.remove();
    renderGeneMapProtein(track, protein, domains || [], { marker, junction, position, showVariant: Boolean(genomic) });
    if (!domains?.length) appendEvidenceText(track, domains ? 'Ensembl lists no Pfam, SMART, or PROSITE domains for this protein.'
        : 'Ensembl protein domains unavailable.', 'gene-map-note');
}

/*
 * ── Coordinate-row parsing ──────────────────────────────────────────────────
 *
 * Users paste variants straight out of spreadsheets, VCFs, MAFs and pipeline
 * reports, so a "row" arrives in many shapes:
 *
 *   X  20148674  EIF1AX  T  TG          tab- or space-separated, gene in the middle
 *   EIF1AX  X  20148674  T  TG          MAF column order (Hugo_Symbol first)
 *   X,20148674,EIF1AX,T,TG              CSV paste
 *   X  20148674  EIF1AX  T  TG  hg19    trailing build//extra columns
 *   X  20148674  -  TG                  MAF-style insertion ("-" reference)
 *
 * Only the first shape used to parse. The rest fell through to the generic
 * "GENE p.Change" branch at the end of normalizeVariantInput, which turned
 * "EIF1AX X 20148674 T TG" into the nonsense query "EIF1AX:p.X" and then
 * reported it as a variant that could not be found. Parsing the row properly —
 * and refusing to guess when it is genuinely ambiguous — is the difference
 * between a working lookup and a misleading error.
 */

// Tokens that carry no allele information and only ever confuse the parser.
const COORDINATE_ROW_NOISE = /^(hg18|hg19|hg38|grch3[678]|b3[678]|chr|snp|snv|ins|del|indel|mnp|somatic|germline|het|hom|\+|\.)$/i;

const isDnaAllele = (t) => /^(?:[ACGTN]+|-)$/i.test(String(t));
const isChromToken = (t) => /^(?:chr)?(?:[0-9]{1,2}|X|Y|M|MT)$/i.test(String(t));

// Split a pasted row on any plausible column separator: whitespace (spaces,
// tabs, newlines), commas, semicolons or pipes. Surrounding quotes are stripped
// because spreadsheet exports like to add them.
function splitCoordinateRow(raw) {
    return String(raw || '')
        .trim()
        // Strip thousands separators inside a coordinate ("20,148,674") before
        // commas are treated as column separators. The grouping pattern is
        // required so a genuine CSV row ("1,12345,A,T") is not welded together.
        .replace(/\b\d{1,3}(?:,\d{3})+(?!\d)/g, (m) => m.replace(/,/g, ''))
        .split(/[\s,;|]+/)
        .map((t) => t.replace(/^["']+|["']+$/g, ''))
        .filter(Boolean);
}

// True when the input looks like a pasted coordinate row rather than HGVS.
// Used to refuse the "GENE p.Change" fallback for rows we could not parse,
// so an unparseable row reports what is wrong instead of querying garbage.
function looksLikeCoordinateRow(raw) {
    const toks = splitCoordinateRow(raw).filter((t) => !COORDINATE_ROW_NOISE.test(t));
    if (toks.length < 4) return false;
    if (/:[gcp]\./i.test(String(raw))) return false;
    for (let i = 0; i < toks.length - 1; i++) {
        if (isChromToken(toks[i]) && /^\d[\d,]*$/.test(toks[i + 1])) return true;
    }
    return false;
}

/*
 * Parse a pasted coordinate row into { chrom, pos, ref, alt, gene }.
 *
 * Strategy: anchor on the chromosome/position pair wherever it sits in the row,
 * then read the alleles out of the tokens that follow. When more than two
 * DNA-like tokens follow the position the last two win, because a gene symbol
 * that happens to spell DNA (TTN, CAT, TAT) is always written before the
 * alleles in every layout above. Returns null when nothing matches, so callers
 * can fall through rather than act on a guess.
 */
function parseCoordinateRow(raw) {
    const all = splitCoordinateRow(raw);
    if (all.length < 4) return null;
    const toks = all.filter((t) => !COORDINATE_ROW_NOISE.test(t));
    if (toks.length < 4) return null;

    // Anchor: a chromosome token immediately followed by a numeric position.
    let chromIdx = -1;
    for (let i = 0; i < toks.length - 1; i++) {
        if (isChromToken(toks[i]) && /^\d[\d,]*$/.test(toks[i + 1])) { chromIdx = i; break; }
    }
    if (chromIdx === -1) return null;

    const chrom = toks[chromIdx].replace(/^chr/i, '').toUpperCase();
    const pos = toks[chromIdx + 1].replace(/,/g, '');
    if (!/^\d+$/.test(pos)) return null;

    const after = toks.slice(chromIdx + 2);
    const dnaIdx = [];
    after.forEach((t, i) => { if (isDnaAllele(t)) dnaIdx.push(i); });
    if (dnaIdx.length < 2) return null;
    // Last two DNA-like tokens are the alleles (see note above).
    const refIdx = dnaIdx[dnaIdx.length - 2];
    const altIdx = dnaIdx[dnaIdx.length - 1];
    // Alleles are adjacent columns in every supported layout; anything else is
    // too ambiguous to guess at.
    if (altIdx !== refIdx + 1) return null;

    // "-" and "." are the MAF/VCF spellings of an absent allele.
    const clean = (t) => (t === '-' || t === '.' ? '' : t.toUpperCase());
    const ref = clean(after[refIdx]);
    const alt = clean(after[altIdx]);
    if (!ref && !alt) return null;

    // Gene: any non-allele alphabetic token, wherever it sits in the row.
    const geneCandidates = toks
        .filter((t, i) => i !== chromIdx && i !== chromIdx + 1)
        .filter((t) => /^[A-Za-z][A-Za-z0-9-]*$/.test(t) && !isChromToken(t));
    const consumed = new Set([after[refIdx], after[altIdx]]);
    const gene = geneCandidates.find((t) => !consumed.has(t) || !isDnaAllele(t)) || null;

    return { chrom, pos, ref, alt, gene: gene ? gene.toUpperCase() : null };
}

// Render a parsed coordinate row as normalised GRCh37 genomic HGVS.
// Trims shared prefix/suffix so VCF-anchored indels ("T" -> "TG") become the
// minimal HGVS event ("g.20148674_20148675insG") the annotation APIs expect.
function coordinateRowToGenomicHgvs(row) {
    if (!row) return null;
    const { chrom, ref, alt } = row;
    const pos = parseInt(row.pos, 10);
    if (!Number.isFinite(pos)) return null;

    if (ref.length === 1 && alt.length === 1) return `chr${chrom}:g.${pos}${ref}>${alt}`;
    // Pure insertion (MAF "-" reference): the new bases sit between pos and pos+1.
    if (!ref) return `chr${chrom}:g.${pos}_${pos + 1}ins${alt}`;
    // Pure deletion (MAF "-" alternate): ref spells out the deleted bases.
    if (!alt) {
        return ref.length === 1
            ? `chr${chrom}:g.${pos}del`
            : `chr${chrom}:g.${pos}_${pos + ref.length - 1}del`;
    }
    // Multi-base ref/alt: trim the shared prefix and suffix to the minimal event.
    // This handles VCF-anchored indels AND same-length pairs carrying context
    // bases ("CT">"CA" is really a T>A substitution) — the annotation APIs index
    // the minimal form, so an untrimmed delins would come back "not found".
    let r = ref;
    let a = alt;
    let start = pos;
    let end = pos + ref.length - 1;
    while (r.length && a.length && r[0] === a[0]) { r = r.slice(1); a = a.slice(1); start += 1; }
    while (r.length && a.length && r[r.length - 1] === a[a.length - 1]) {
        r = r.slice(0, -1); a = a.slice(0, -1); end -= 1;
    }
    // Identical ref and alt describe no variant at all — refuse rather than
    // sending a nonsense delins to the annotation APIs.
    if (!r && !a) return null;
    if (!a) {
        return start === end ? `chr${chrom}:g.${start}del` : `chr${chrom}:g.${start}_${end}del`;
    }
    if (!r) {
        // Insertion between the flanking bases left after trimming.
        return `chr${chrom}:g.${end}_${end + 1}ins${a}`;
    }
    if (r.length === 1 && a.length === 1) return `chr${chrom}:g.${start}${r}>${a}`;
    return start === end
        ? `chr${chrom}:g.${start}delins${a}`
        : `chr${chrom}:g.${start}_${end}delins${a}`;
}

// Build a genomic coordinate tuple from either raw user input (preferred) or a
// normalised g. variant. Returns { chrom, pos, ref, alt, start, end, type } when
// enough information is available, else null.
//
// `ref`/`alt` are null for notations that do not spell the alleles out (plain
// del/dup/inv). Position data is still returned in that case, so coordinate-only
// consumers — the UCSC link, the ClinVar region pull, the nearby-variant plot —
// keep working for indels; allele-dependent consumers resolve the bases against
// the reference sequence via resolveVcfAlleles().
function buildVariantCoordinateTuple(rawInput, gVariant) {
    // Reuse the row parser the query normaliser uses, so every layout that can be
    // looked up also produces working gnomAD/UCSC/SpliceAI coordinates rather
    // than falling back to the less precise g.-string parse.
    const parseTokenInput = (raw) => {
        const row = parseCoordinateRow(raw);
        if (!row) return null;
        let startNum = Number(row.pos);
        if (!Number.isFinite(startNum)) return null;
        let ref = row.ref;
        let alt = row.alt;
        // Same-length pairs may carry shared context bases ("CT">"CA" is really a
        // T>A one base along). VCF SNVs/MNVs need no anchor base, so trim to the
        // minimal representation — the one gnomAD and SpliceAI index. Indels keep
        // their anchored VCF form untouched.
        if (ref.length === alt.length && ref.length > 1) {
            while (ref.length > 1 && ref[0] === alt[0]) {
                ref = ref.slice(1); alt = alt.slice(1); startNum += 1;
            }
            while (ref.length > 1 && ref[ref.length - 1] === alt[alt.length - 1]) {
                ref = ref.slice(0, -1); alt = alt.slice(0, -1);
            }
        }
        return {
            chrom: `chr${row.chrom}`, pos: String(startNum), ref, alt,
            start: startNum, end: startNum + Math.max(ref.length, 1) - 1,
            type: ref.length === 1 && alt.length === 1 ? 'sub' : 'delins'
        };
    };
    // Parse any genomic HGVS form (sub / del / dup / ins / inv / delins).
    const parseHgvs = (gv) => {
        const desc = parseGenomicHgvs(gv);
        if (!desc) return null;
        return {
            chrom: desc.chrom,
            pos: String(desc.start),
            ref: desc.type === 'sub' ? desc.refSeq : null,
            alt: desc.type === 'sub' ? desc.altSeq : null,
            start: desc.start,
            end: desc.end,
            type: desc.type
        };
    };
    return parseTokenInput(rawInput) || parseHgvs(gVariant) || null;
}

// Build a GRCh37 genomic HGVS string from a VEP result object.
//
// VEP resolves gene-level cDNA HGVS ("TSC2:c.4952delA") that the variant recoder
// can miss, and its response already carries the genomic location — but the app
// used to read only the consequence off it, leaving the g. field showing the
// user's own query and every coordinate-derived card dark.
//
// VEP's coordinate conventions: a deletion's start..end span the deleted bases; an
// insertion is reported with start = end + 1 and a "-" reference.
function buildGenomicHgvsFromVep(vepResult) {
    if (!vepResult) return '';
    const chrom = String(vepResult.seq_region_name || '').replace(/^chr/i, '').toUpperCase();
    const start = Number(vepResult.start);
    const end = Number(vepResult.end);
    const alleles = String(vepResult.allele_string || '').split('/');
    if (!/^[0-9XYMT]+$/.test(chrom) || !Number.isFinite(start) || !Number.isFinite(end)) return '';
    // A name on a transcript is answered in that transcript's strand. The
    // coordinates are the genome's; the bases are not: "NM_004985.5:c.34_36dup"
    // (KRAS, minus strand) comes back as "-/GGT" with strand -1, which on the
    // genome is the insertion of ACC. Taken as they stood, the duplication of
    // a glycine became c.33_34insACC, p.Ala11_Gly12insThr — another variant,
    // shown as the answer — and a substitution came out with a reference base
    // the genome does not hold there ("c.35G>A": G/A at a position that is C).
    const minus = Number(vepResult.strand) === -1;
    const oriented = bases => (minus && /^[ACGTN]+$/.test(bases) ? reverseComplementSeq(bases) : bases);
    const ref = oriented(String(alleles[0] || '').toUpperCase());
    const alt = oriented(String(alleles[1] || '').toUpperCase());
    if (!ref || !alt) return '';
    if (ref === '-') {
        // Insertion between `end` and `start` (VEP reports start = end + 1).
        if (!/^[ACGTN]+$/.test(alt)) return '';
        return `chr${chrom}:g.${end}_${start}ins${alt}`;
    }
    if (alt === '-') {
        return start === end
            ? `chr${chrom}:g.${start}del`
            : `chr${chrom}:g.${start}_${end}del`;
    }
    if (!/^[ACGTN]+$/.test(ref) || !/^[ACGTN]+$/.test(alt)) return '';
    if (ref.length === 1 && alt.length === 1) return `chr${chrom}:g.${start}${ref}>${alt}`;
    return start === end
        ? `chr${chrom}:g.${start}delins${alt}`
        : `chr${chrom}:g.${start}_${end}delins${alt}`;
}

function reverseComplementSeq(seq) {
    const comp = { A: 'T', T: 'A', C: 'G', G: 'C', N: 'N' };
    return String(seq || '').toUpperCase().split('').reverse().map((b) => comp[b] || 'N').join('');
}

// GRCh37 reference bases for an inclusive 1-based interval, as Ensembl serves them.
async function fetchEnsemblReferenceSequence(c, start, end, timeoutMs) {
    const url = `https://grch37.rest.ensembl.org/sequence/region/human/${c}:${start}..${end}?content-type=text/plain`;
    const res = await fetchWithTimeout(url, { headers: { 'Accept': 'text/plain' } }, timeoutMs);
    if (!res.ok) throw new Error(`Ensembl sequence request failed (${res.status})`);
    const seq = (await res.text()).trim().toUpperCase();
    if (!/^[ACGTN]+$/.test(seq) || seq.length !== end - start + 1) {
        throw new Error('Unexpected Ensembl sequence payload');
    }
    return seq;
}

// UCSC's name for a GRCh37 chromosome, '' for anything else. hg19 is GRCh37's
// primary assembly base for base; its "chrM" is an older mitochondrial sequence,
// and the one GRCh37 (and Ensembl's "MT") uses, the rCRS, is its "chrMT".
function ucscHg19Chromosome(c) {
    const name = String(c || '').replace(/^chr/i, '').toUpperCase();
    if (name === 'MT') return 'chrMT';
    return /^(?:[1-9]|1\d|2[0-2]|X|Y)$/.test(name) ? `chr${name}` : '';
}

// The same bases from the UCSC Genome Browser's copy of the assembly (hg19).
// Its API counts the start from 0, and writes repeats in lower case.
async function fetchUcscReferenceSequence(c, start, end, timeoutMs) {
    const chrom = ucscHg19Chromosome(c);
    if (!chrom) throw new Error(`UCSC has no GRCh37 sequence named ${c}`);
    const url = `https://api.genome.ucsc.edu/getData/sequence?genome=hg19&chrom=${chrom}&start=${start - 1}&end=${end}`;
    const res = await fetchWithTimeout(url, { headers: { 'Accept': 'application/json' } }, timeoutMs);
    if (!res.ok) throw new Error(`UCSC sequence request failed (${res.status})`);
    const data = await res.json();
    const seq = String((data && data.dna) || '').trim().toUpperCase();
    // (What it says it sent is what was asked for: the same stretch of the same assembly.)
    const asAsked = data && data.genome === 'hg19' && data.chrom === chrom && Number(data.start) === start - 1 && Number(data.end) === end;
    if (!asAsked || !/^[ACGTN]+$/.test(seq) || seq.length !== end - start + 1) {
        throw new Error('Unexpected UCSC sequence payload');
    }
    return seq;
}

/*
 * Fetch GRCh37 reference bases for an inclusive 1-based interval.
 *
 * Ensembl is asked first. Its sequence service fails on its own at times —
 * HTTP 500 for every region, while its recoder and VEP go on answering — and
 * everything that reads the reference then went without: an allele could not
 * be confirmed, a row's alleles were not left-aligned, the allele's other
 * records were not looked for, and an in-frame insertion on the reverse strand
 * lost its protein name, which is shown only for a spelling known to be
 * left-aligned ("X 20156693 EIF1AX C CAGATTC…TCT": p.Arg12_Ser21dup became
 * "p.: N/A"). So where Ensembl fails, or has not answered after a short head
 * start, UCSC's copy of the same assembly is asked as well, and the first of
 * the two to give the bases is taken. Both get what is left of `timeoutMs`,
 * counted from the start: a read is not waited for longer than before.
 */
async function fetchGrch37ReferenceSequence(chrom, start, end, timeoutMs = API_TIMEOUT_MS.ensemblSequence) {
    const c = String(chrom || '').replace(/^chr/i, '');
    if (!c || !Number.isFinite(start) || !Number.isFinite(end) || end < start) return null;
    const began = Date.now();
    let ensemblErr = null;
    const ensembl = fetchEnsemblReferenceSequence(c, start, end, timeoutMs).catch((err) => { ensemblErr = err; return null; });
    const pending = Symbol('pending');
    let headStart;
    const early = await Promise.race([
        ensembl,
        new Promise((resolve) => { headStart = setTimeout(() => resolve(pending), API_TIMEOUT_MS.referenceHeadStart); })
    ]);
    clearTimeout(headStart);
    if (early && early !== pending) return early;
    const ucsc = fetchUcscReferenceSequence(c, start, end, timeoutMs - (Date.now() - began)).catch((err) => {
        console.warn('UCSC reference sequence unavailable:', err);
        return null;
    });
    const seq = early === pending
        // Ensembl is still working: whichever of the two has the bases first.
        ? await new Promise((resolve) => {
            let left = 2;
            for (const source of [ensembl, ucsc]) {
                source.then((value) => {
                    left -= 1;
                    if (value || left === 0) resolve(value || null);
                });
            }
        })
        // Ensembl has already failed.
        : await ucsc;
    if (seq) return seq;
    // Neither has them (the promise above resolves null only then). The error
    // told is Ensembl's: it is the service the page reads the reference from.
    await ensembl;
    throw ensemblErr || new Error('GRCh37 reference sequence unavailable');
}

// Turn an HGVS g. descriptor into anchored VCF-style alleles using a reference
// window. `windowStart` is the 1-based coordinate of seq[0].
//
// HGVS describes indels by the affected span and shifts them 3'; VCF (and therefore
// gnomAD, SpliceAI and every VCF-derived resource) anchors them on the preceding
// base. Without this conversion an indel has no ref/alt at all, which is why the
// allele-dependent cards go blank for anything more complex than a substitution.
function vcfAllelesFromGenomicHgvs(desc, windowStart, seq) {
    if (!desc || !seq) return null;
    const baseAt = (p) => seq[p - windowStart] || '';
    const sliceAt = (a, b) => seq.slice(a - windowStart, b - windowStart + 1);
    const { start, end, type } = desc;
    switch (type) {
        case 'sub': {
            const ref = desc.refSeq || baseAt(start);
            if (!ref || !desc.altSeq) return null;
            return { pos: start, ref, alt: desc.altSeq };
        }
        case 'delins': {
            const ref = sliceAt(start, end) || desc.refSeq;
            if (!ref || !desc.altSeq) return null;
            return { pos: start, ref, alt: desc.altSeq };
        }
        case 'del': {
            const deleted = sliceAt(start, end);
            const anchor = baseAt(start - 1);
            if (!deleted || !anchor) return null;
            return { pos: start - 1, ref: anchor + deleted, alt: anchor };
        }
        case 'dup': {
            // The duplicated copy is inserted immediately after `end`.
            const duplicated = sliceAt(start, end);
            const anchor = baseAt(end);
            if (!duplicated || !anchor) return null;
            return { pos: end, ref: anchor, alt: anchor + duplicated };
        }
        case 'ins': {
            // g.START_ENDins uses START as the base preceding the insertion point
            // — and END is the base after it. "g.25398280_25398285insCCA" or
            // "g.25398280insCCA" names no place to insert at: Ensembl refuses
            // both, and reading them as "after START" made an allele up.
            if (end !== start + 1) return null;
            const anchor = baseAt(start);
            if (!anchor || !desc.altSeq) return null;
            return { pos: start, ref: anchor, alt: anchor + desc.altSeq };
        }
        case 'inv': {
            const ref = sliceAt(start, end);
            if (!ref) return null;
            return { pos: start, ref, alt: reverseComplementSeq(ref) };
        }
        default:
            return null;
    }
}

// Left-align VCF alleles against the reference (the bcftools/vt normalisation).
// gnomAD stores the 5'-most representation while HGVS uses the 3'-most, so an
// indel in a repeat looks like a different variant unless it is normalised —
// e.g. CFTR F508del is g.117199646_117199648del in HGVS but 117199644 ATCT>A in
// gnomAD. Returns the input unchanged when the reference window runs out.
function leftNormalizeVcfAlleles(pos, ref, alt, windowStart, seq) {
    let p = Number(pos);
    let r = String(ref || '').toUpperCase();
    let a = String(alt || '').toUpperCase();
    if (!Number.isFinite(p) || !r || !a) return { pos, ref, alt };
    // Bounded so a malformed window can never spin here.
    for (let i = 0; i < 500; i++) {
        if (r.length > 0 && a.length > 0 && r[r.length - 1] === a[a.length - 1]) {
            r = r.slice(0, -1);
            a = a.slice(0, -1);
            continue;
        }
        if (r.length === 0 || a.length === 0) {
            const prevBase = seq && seq[p - 1 - windowStart];
            if (!prevBase) break;
            r = prevBase + r;
            a = prevBase + a;
            p -= 1;
            continue;
        }
        break;
    }
    // A fully consumed allele means we walked off the window; keep the input.
    if (!r || !a) return { pos, ref, alt };
    return { pos: p, ref: r, alt: a };
}

// Widest indel we will try to express as VCF alleles. Larger events are structural
// and are not represented as ref/alt strings by gnomAD or SpliceAI anyway.
const MAX_VCF_ALLELE_SPAN = 1000;
// Padding fetched on each side of the variant so left-alignment has room to shift.
const VCF_NORMALIZATION_PAD = 60;

/*
 * A pasted row's insertion or deletion in the spelling VCF-derived resources
 * hold it under: { pos, ref, alt }, or null when it is that spelling already,
 * is not an indel, or the reference cannot say.
 *
 * A row's alleles were passed on as typed, and not every row is left-aligned.
 * CFTR F508del pasted as "7 117199645 CFTR TCTT T" resolved to the right
 * variant (ClinVar 7105, rs113993960) and was then put to gnomAD and SpliceAI
 * as 7-117199645-TCTT-T — which gnomAD v4.1 answers "Not found": it holds the
 * variant as 7-117199644-ATCT-A, 18,037 alleles. The same was fixed earlier
 * for alleles taken from a MyVariant record (leftAlignedVcfBlock); this is the
 * one source that fix did not reach.
 *
 * Left-aligned, and with no more shared leading bases than the one that
 * anchors it ("CATCT > CA" is "ATCT > A", one base along).
 *
 * `stretch` — { chrom, start, end } — names a stretch of reference to read
 * instead of the 60 bases either side: the lookup has one in hand around an
 * indel (gatherAlleleRecords), and reading that one costs no request.
 */
async function leftAlignedRowAlleles(chrom, pos, ref, alt, fetchReference = fetchGrch37ReferenceSequence, stretch = null) {
    const start = Number(pos);
    const r = String(ref || '').toUpperCase();
    const a = String(alt || '').toUpperCase();
    if (!Number.isInteger(start) || r.length === a.length || !/^[ACGT]+$/.test(r) || !/^[ACGT]+$/.test(a)) return null;
    if (Math.max(r.length, a.length) > MAX_VCF_ALLELE_SPAN) return null;
    // (The stretch offered has to hold the row, with a base to spare either side.)
    const holdsRow = stretch && stretch.start < start && stretch.end > start + r.length;
    const windowStart = holdsRow ? stretch.start : Math.max(1, start - VCF_NORMALIZATION_PAD);
    const windowEnd = holdsRow ? stretch.end : start + r.length + VCF_NORMALIZATION_PAD;
    let seq = null;
    try {
        seq = await fetchReference(holdsRow ? stretch.chrom : chrom, windowStart, windowEnd);
    } catch (err) {
        console.warn('Reference sequence unavailable for a row\'s alleles', err);
    }
    // The row's REF has to be what the reference holds there: sliding other
    // bases along it would mean nothing.
    if (!seq || String(seq).slice(start - windowStart, start - windowStart + r.length).toUpperCase() !== r) return null;
    const shifted = leftNormalizeVcfAlleles(start, r, a, windowStart, String(seq).toUpperCase());
    let at = Number(shifted.pos);
    let shiftedRef = shifted.ref;
    let shiftedAlt = shifted.alt;
    while (shiftedRef.length > 1 && shiftedAlt.length > 1 && shiftedRef[0] === shiftedAlt[0]) {
        shiftedRef = shiftedRef.slice(1);
        shiftedAlt = shiftedAlt.slice(1);
        at += 1;
    }
    if (at === start && shiftedRef === r && shiftedAlt === a) return null;
    return { pos: String(at), ref: shiftedRef, alt: shiftedAlt };
}

// Resolve GRCh37 VCF-style alleles for the queried variant.
//
// Order of preference:
//   1. alleles already present in the tuple (raw token input, or a substitution)
//      — an indel among them left-aligned (leftAlignedRowAlleles)
//   2. MyVariant.info's `vcf` block, when the variant is indexed there
//   3. the reference sequence, for indels that carry no alleles in their notation
//
// Returns { chrom, pos, ref, alt, source } or null. Never throws.
// `fetchReference` — the lookup's own reader, which remembers what it has read.
async function resolveVcfAlleles(rawInput, gVariant, annotation, fetchReference = null) {
    const tuple = buildVariantCoordinateTuple(rawInput, gVariant);
    if (!tuple || !tuple.chrom) return null;
    const chrom = tuple.chrom.replace(/^chr/i, '');
    if (tuple.ref && tuple.alt && tuple.ref !== '-' && tuple.alt !== '-') {
        const typed = { chrom, pos: String(tuple.pos), ref: tuple.ref, alt: tuple.alt, source: 'notation' };
        // The window the lookup has read around this indel for its other
        // records (gatherAlleleRecords asks for exactly this one).
        const indel = fetchReference ? parseGenomicHgvs(gVariant) : null;
        const inHand = indel && ['ins', 'dup', 'del'].includes(indel.type) && indel.end - indel.start <= MAX_SIBLING_EVENT
            ? { chrom: indel.chrom, start: Math.max(1, indel.start - SIBLING_REFERENCE_PAD), end: indel.end + SIBLING_REFERENCE_PAD }
            : null;
        const leftAligned = await leftAlignedRowAlleles(chrom, tuple.pos, tuple.ref, tuple.alt,
            (inHand && fetchReference) || undefined, inHand).catch(() => null);
        // (`asTyped`: the row as it was pasted, for the line that shows the other.)
        return leftAligned
            ? { chrom, ...leftAligned, source: 'reference', asTyped: `${chrom}-${typed.pos}-${typed.ref}-${typed.alt}` }
            : typed;
    }
    const vcfData = annotation && annotation.vcf;
    const vcfRef = vcfData && String(vcfData.ref || '').toUpperCase();
    const vcfAlt = vcfData && String(vcfData.alt || '').toUpperCase();
    if (vcfRef && vcfAlt && /^[ACGTN]+$/.test(vcfRef) && /^[ACGTN]+$/.test(vcfAlt)) {
        const vcfPos = vcfData.position ?? vcfData.pos ?? tuple.pos;
        return { chrom, pos: String(vcfPos), ref: vcfRef, alt: vcfAlt, source: 'myvariant' };
    }
    const desc = parseGenomicHgvs(gVariant);
    if (!desc) return null;
    if (desc.end - desc.start > MAX_VCF_ALLELE_SPAN) return null;
    const windowStart = Math.max(1, desc.start - VCF_NORMALIZATION_PAD);
    const windowEnd = desc.end + VCF_NORMALIZATION_PAD;
    try {
        const seq = await fetchGrch37ReferenceSequence(chrom, windowStart, windowEnd);
        if (!seq) return null;
        const anchored = vcfAllelesFromGenomicHgvs(desc, windowStart, seq);
        if (!anchored) return null;
        const normalized = leftNormalizeVcfAlleles(anchored.pos, anchored.ref, anchored.alt, windowStart, seq);
        return { chrom, pos: String(normalized.pos), ref: normalized.ref, alt: normalized.alt, source: 'reference' };
    } catch (err) {
        console.warn('VCF allele resolution failed', err);
        return null;
    }
}

/*
 * ── Allele identity for indels ──────────────────────────────────────────────
 *
 * A substitution has exactly one spelling. Everything else has several: HGVS
 * shifts an indel to the 3'-most position it can occupy and renames an
 * insertion that repeats its neighbour a duplication; VCF left-aligns; and the
 * recoder answers in whichever of those it was not asked in. So
 *
 *   chrX:g.20156693_20156694insAGATTCATTCTCATTCTTACCCCTGCGTCT   pasted row
 *   chrX:g.20156694_20156723dup                                  Ensembl
 *
 * are one allele, and comparing the two STRINGS says they are not — which is
 * how a correctly resolved variant came to be refused as an "identity
 * mismatch". The converse is just as real: g.32906698_32906699insCA and
 * g.32906699_32906700insCA read like the same event and are different alleles.
 *
 * Only the reference settles it: apply each description to the same stretch
 * of sequence and compare what comes out. No alignment or shifting heuristics
 * are involved, so there is nothing to get subtly wrong in a repeat.
 */

// Apply a parsed genomic HGVS descriptor to a reference window (`seq`, whose
// first base is 1-based `windowStart`) and return the resulting sequence.
// Returns null when the descriptor cannot be applied inside that window, or
// spells out reference bases the window does not contain.
function applyGenomicHgvsToReference(desc, windowStart, seq) {
    if (!desc || !seq || desc.type === 'region') return null;
    const windowEnd = windowStart + seq.length - 1;
    // A deletion is anchored on the base before it and an insertion sits
    // against the base after it, so demand one base of margin on either side.
    if (desc.start - 1 < windowStart || desc.end + 1 > windowEnd) return null;
    // Notation that names its own reference bases (g.123A>T, delAAT) has to
    // agree with the reference it is being applied to. If it does not, it
    // describes some other sequence and no comparison made here means anything.
    if (desc.refSeq && seq.slice(desc.start - windowStart, desc.end - windowStart + 1) !== desc.refSeq) return null;
    const alleles = vcfAllelesFromGenomicHgvs(desc, windowStart, seq);
    if (!alleles) return null;
    const offset = alleles.pos - windowStart;
    return seq.slice(0, offset) + alleles.alt + seq.slice(offset + alleles.ref.length);
}

// The reference as the identity checks read it: the same request, on the
// shorter leash described at API_TIMEOUT_MS.identityReference.
function fetchIdentityReference(chrom, start, end) {
    return fetchGrch37ReferenceSequence(chrom, start, end, API_TIMEOUT_MS.identityReference);
}

// Do two genomic HGVS strings describe the same allele? true / false when both
// can be applied to the window; null when either cannot — "cannot tell" must
// never be read as "different".
function sameGenomicAllele(a, b, windowStart, seq) {
    const descA = parseGenomicHgvs(a);
    const descB = parseGenomicHgvs(b);
    if (!descA || !descB) return null;
    if (descA.chrom !== descB.chrom) return false;
    const resultA = applyGenomicHgvsToReference(descA, windowStart, seq);
    const resultB = applyGenomicHgvsToReference(descB, windowStart, seq);
    if (resultA === null || resultB === null) return null;
    return resultA === resultB;
}

/*
 * Two alleles that cannot be the same one, shown without the reference.
 *
 * Whether two spellings of an indel are one allele is normally read off the
 * reference — and Ensembl's sequence endpoint is the one the comparison then
 * depends on. When it is down the answer was "cannot tell" for every pair, and
 * a MyVariant record whose ClinVar entry belongs to the neighbouring allele was
 * shown, classification and all, for the allele typed. Two things need no
 * reference:
 *
 *   - Alleles that change the sequence length by different amounts differ.
 *     MyVariant files ClinVar's g.41209082dup (one base) under
 *     g.41209079_41209080dup (two).
 *   - An insertion slid k positions along a repeat has its bases rotated by k:
 *     insCA at 699^700 is, if anything, insAC at 700^701 — never insCA there.
 *     (If S·W = W·T for the bases W between the two sites, T is S rotated by
 *     |W|.) MyVariant files ClinVar's g.32906700_32906701insCA under
 *     g.32906699_32906700insCA.
 *
 * Returns true only on such a proof; false means "the reference must decide".
 */
function netLengthChange(desc) {
    if (!desc) return null;
    const span = desc.end - desc.start + 1;
    // Bases spelled out that do not fill the stated span: not a notation to reason from.
    if (desc.refSeq && desc.type !== 'sub' && desc.refSeq.length !== span) return null;
    switch (desc.type) {
        case 'sub': case 'inv': return 0;
        case 'ins': return desc.altSeq ? desc.altSeq.length : null;
        case 'dup': return span;
        case 'del': return -span;
        case 'delins': return desc.altSeq ? desc.altSeq.length - span : null;
        default: return null;
    }
}
function provablyDifferentAlleles(a, b) {
    if (!a || !b) return false;
    if (a.chrom !== b.chrom) return true;
    const changeA = netLengthChange(a);
    const changeB = netLengthChange(b);
    if (changeA !== null && changeB !== null && changeA !== changeB) return true;
    // Two insertions written "g.N_N+1ins…", bases given.
    const plainInsertion = d => d.type === 'ins' && d.altSeq && d.end === d.start + 1;
    if (plainInsertion(a) && plainInsertion(b) && a.altSeq.length === b.altSeq.length) {
        const n = a.altSeq.length;
        const shift = (((b.start - a.start) % n) + n) % n;
        return a.altSeq.slice(shift) + a.altSeq.slice(0, shift) !== b.altSeq;
    }
    return false;
}

// Furthest apart two spellings of one indel are ever expected to sit, and the
// widest stretch of reference fetched to compare them. Repeat tracts that let
// an indel slide are tens of bases long; a "re-spelling" kilobases away is a
// different locus, and an event wider than this is structural.
const MAX_ALLELE_CHECK_SPAN = 10000;

// Is there anything for the reference to decide? Only when the input names a
// chromosomal GRCh37 allele and the resolved variant is spelled differently.
// Transcript and protein queries, LRG_/NG_ coordinates and bare spans give the
// resolved variant nothing to be held to. Returns the normalised pair, or null.
function genomicRespelling(query, resolved) {
    const queryId = normalizedGenomicId(query);
    const resolvedId = normalizedGenomicId(resolved);
    if (!queryId || !resolvedId || queryId === resolvedId) return null;
    const entered = parseGenomicHgvs(queryId);
    if (!entered || entered.type === 'region') return null;
    return { queryId, resolvedId, entered };
}

/*
 * Is `resolved` the allele the genomic `query` asked for, however each is
 * spelled? Returns { status, detail }:
 *
 *   'not-needed'  same spelling, or no chromosomal allele to compare against
 *   'same'        different spellings, proven against GRCh37 to be one allele
 *   'different'   proven to be two alleles — the caller must not present it
 *   'unverified'  could not be checked (reference unavailable, event too large)
 *
 * Never throws: an unreachable reference must not turn a resolvable variant
 * into an error. `fetchReference` is injectable for the test suite.
 */
async function compareGenomicAlleles(query, resolved, fetchReference = fetchIdentityReference) {
    const respelling = genomicRespelling(query, resolved);
    if (!respelling) return { status: 'not-needed', detail: '' };
    const { queryId, resolvedId, entered: q } = respelling;
    const r = parseGenomicHgvs(resolvedId);
    // The input is an allele; a resolved form this parser cannot read, or a
    // bare span, cannot be shown to be the same one.
    if (!r || r.type === 'region') return { status: 'unverified', detail: 'notation cannot be compared' };
    if (q.chrom !== r.chrom) return { status: 'different', detail: `on ${r.chrom}, not ${q.chrom}` };
    const gap = Math.max(q.start, r.start) - Math.min(q.end, r.end);
    if (gap > MAX_ALLELE_CHECK_SPAN) {
        return { status: 'different', detail: `${gap.toLocaleString('en-US')} bp from the input position` };
    }
    const windowStart = Math.max(1, Math.min(q.start, r.start) - 2);
    const windowEnd = Math.max(q.end, r.end) + 2;
    if (windowEnd - windowStart > MAX_ALLELE_CHECK_SPAN) {
        return { status: 'unverified', detail: 'event too large to compare base by base' };
    }
    let seq = null;
    try {
        seq = await fetchReference(q.chrom, windowStart, windowEnd);
    } catch (err) {
        console.warn('Reference sequence unavailable for allele comparison', err);
    }
    if (!seq) {
        // Some pairs need no reference to be told apart (see provablyDifferentAlleles).
        return provablyDifferentAlleles(q, r)
            ? { status: 'different', detail: '' }
            : { status: 'unverified', detail: 'reference sequence unavailable' };
    }
    const same = sameGenomicAllele(queryId, resolvedId, windowStart, seq);
    if (same === null) return { status: 'unverified', detail: 'notation does not fit the reference' };
    return { status: same ? 'same' : 'different', detail: '' };
}

/*
 * ── Reference bases the input itself states ─────────────────────────────────
 *
 * A pasted row carries a REF column and HGVS can spell its bases out
 * ("delAAT"), but neither survives into the lookup: the row is reduced to the
 * minimal event, and Ensembl ignores spelled-out bases on anything but a
 * substitution (it answers chr7:g.117199645_117199647delAAA as F508del,
 * though the reference there is TCT). So an indel given in the wrong build —
 * GRCh38 coordinates with the GRCh38 box unticked is the usual way — resolved
 * to whatever sits at those numbers in GRCh37 and was presented as the answer.
 *
 * Stated bases that are not what GRCh37 holds are evidence against the input,
 * not something to work around, so they are checked and a mismatch is refused.
 * Substitutions are left out: their REF is part of the MyVariant id and Ensembl
 * rejects a wrong one itself, and checking them would put an Ensembl request
 * on the commonest lookup there is.
 */

// { chrom, start, bases } for the reference bases the input states, or null.
function statedReferenceBases(rawInput, query) {
    const row = parseCoordinateRow(rawInput);
    if (row && row.ref && !(row.ref.length === 1 && row.alt.length === 1)) {
        return { chrom: `chr${row.chrom}`, start: Number(row.pos), bases: row.ref };
    }
    const desc = parseGenomicHgvs(normalizedGenomicId(query));
    if (desc && desc.refSeq && desc.type !== 'sub') return { chrom: desc.chrom, start: desc.start, bases: desc.refSeq };
    return null;
}

// Does GRCh37 hold those bases there? Returns { status, actual } with status
// 'matches', 'mismatch', or 'unverified' when the reference cannot be read.
// Never throws; `fetchReference` is injectable for the test suite.
async function verifyStatedReference(stated, fetchReference = fetchIdentityReference) {
    const unverified = { status: 'unverified', actual: '' };
    if (!stated || !/^[ACGT]+$/.test(stated.bases) || stated.bases.length > MAX_VCF_ALLELE_SPAN) return unverified;
    let seq = null;
    try {
        seq = await fetchReference(stated.chrom, stated.start, stated.start + stated.bases.length - 1);
    } catch (err) {
        console.warn('Reference sequence unavailable for checking the stated bases', err);
    }
    if (!seq) return unverified;
    return { status: seq === stated.bases ? 'matches' : 'mismatch', actual: seq };
}

/*
 * ── MyVariant's id versus the ClinVar HGVS in the same record ───────────────
 *
 * `_id` is MyVariant's own construction, and for records it builds from
 * ClinVar it is often not the allele ClinVar describes. Measured over 200
 * ClinVar records of each kind (BRCA1, BRCA2, TP53, MLH1, APC), comparing the
 * id with the GRCh37 genomic HGVS in the record's own ClinVar block:
 *
 *   insertions     49 / 200  name a different allele (the position comes from
 *                            one normalisation, the inserted bases from another)
 *   duplications  199 / 200  are written "g.A_Bdup" with the insertion FLANKS,
 *                            which as HGVS duplicates those two bases instead
 *   deletions       0 / 200  and delins 0 / 200 — there is no inserted
 *                            sequence to get out of step
 *
 * The site read the id as genomic HGVS. BRCA1 c.5266dupC (5382insC, ClinVar
 * 17677) is filed under chr17:g.41209079_41209080dup while its ClinVar block
 * says NC_000017.10:g.41209082dup, so the lookup showed the right ClinVar
 * record beside VCF 17-41209078-C-CTG — a 2-bp insertion — and asked gnomAD
 * and SpliceAI about that allele instead of 17-41209079-T-TG.
 *
 * ClinVar's HGVS is the authority for a ClinVar variant, so the two are
 * compared against the reference and, where they disagree, the record is put
 * right for whatever the lookup was actually for.
 */

// The GRCh37 genomic HGVS a MyVariant record's own ClinVar block gives for the
// variant, in chr form; '' when it gives none this parser can read.
function clinvarGenomicAllele(record) {
    for (const clinvar of [].concat(record?.clinvar || [])) {
        for (const hgvs of [].concat(clinvar?.hgvs?.genomic || [])) {
            if (assemblyFromNcAccession(hgvs) !== 'GRCh37') continue;
            const chrForm = ncGenomicToChr(hgvs);
            if (chrForm && parseGenomicHgvs(chrForm)) return chrForm;
        }
    }
    return '';
}

// The gene in a ClinVar preferred name, "NM_005228.5(EGFR):c.2300_2308dup
// (p.Ala767_Val769dup)" → "EGFR"; '' when there is none.
function clinvarPreferredGene(clinvar) {
    for (const rcv of [].concat(clinvar?.rcv || [])) {
        const m = String(rcv?.preferred_name || '').match(/^[A-Z]{2}_\d+(?:\.\d+)?\(([A-Za-z0-9-]+)\):/);
        if (m) return m[1];
    }
    return '';
}

// Did a name search find this record through what ClinVar calls the variant,
// rather than through what MyVariant attached to the record's own id?
//
// Only the ClinVar block travels with the ClinVar variant. Everything else in
// the record — vcf, snpEff, population frequencies, and dbSNP too — was merged
// in by id: the 5382insC record carries ClinVar's rs80357906 inside the
// ClinVar block and, beside it, a dbSNP block for rs2051500205, the literal
// 2-bp duplication its id spells.
function recordFoundThroughClinvar(record, query) {
    return Boolean(record?.clinvar) && hitMatchesVariantQuery({ _id: record._id, clinvar: record.clinvar }, query);
}

/*
 * Returns { record, status, clinvarAllele }:
 *
 *   'consistent'       the id and ClinVar's HGVS agree, or there is nothing to
 *                      compare — record returned untouched
 *   'unverified'       they are spelled differently and the reference could
 *                      not be consulted — record returned untouched
 *   'rekeyed'          the lookup was for the ClinVar variant
 *                      (`foundThroughClinvar`): the record is re-keyed to
 *                      ClinVar's allele and keeps only what ClinVar said, since
 *                      everything MyVariant computed from the id (vcf, snpEff,
 *                      population frequencies) describes the other allele
 *   'clinvar-dropped'  the lookup was for the id's own allele: the ClinVar
 *                      block is about a different variant and is removed.
 *                      `record` is null when nothing else was filed there.
 *
 * `compare` is injectable for the test suite.
 */
async function reconcileClinvarAllele(record, foundThroughClinvar, compare = compareGenomicAlleles) {
    const untouched = { record, status: 'consistent', clinvarAllele: '' };
    const own = parseGenomicHgvs(normalizedGenomicId(record?._id));
    if (!own || (own.type !== 'ins' && own.type !== 'dup')) return untouched;
    const clinvarAllele = clinvarGenomicAllele(record);
    if (!clinvarAllele) return untouched;
    const verdict = await compare(record._id, clinvarAllele);
    if (verdict.status !== 'different') {
        return { record, status: verdict.status === 'unverified' ? 'unverified' : 'consistent', clinvarAllele };
    }
    const { clinvar, ...rest } = record;
    if (foundThroughClinvar) {
        // `_myvariant_id` keeps the provenance visible in the raw-JSON panel.
        const rekeyed = { _id: clinvarAllele, _myvariant_id: record._id, clinvar };
        // MyVariant keeps ONE of the genes ClinVar lists, and for a locus with an
        // overlapping antisense gene it can be that one: every EGFR exon 20
        // insertion is labelled EGFR-AS1. ClinVar's preferred name states the
        // gene the variant is named in — "NM_005228.5(EGFR):c.2300_2308dup".
        const namedGene = clinvarPreferredGene(clinvar);
        if (namedGene) rekeyed.dbnsfp = { genename: namedGene };
        return { record: rekeyed, status: 'rekeyed', clinvarAllele };
    }
    const bookkeeping = new Set(['chrom', 'hg19', 'hg38', 'observed']);
    const hasContent = Object.keys(rest).some(key => !key.startsWith('_') && !bookkeeping.has(key));
    return { record: hasContent ? rest : null, status: 'clinvar-dropped', clinvarAllele };
}

/*
 * ── One allele, several MyVariant ids ───────────────────────────────────────
 *
 * MyVariant keys a record by the spelling its source used, and its sources
 * spell an indel in a repeat differently. One allele is therefore several
 * records, each holding only what one family of sources knew about it:
 *
 *   BRCA1 c.5266dup (5382insC)
 *     chr17:g.41209082dup              dbSNP: rs80357906              3'-most (HGVS)
 *     chr17:g.41209079_41209080insG    gnomAD, ExAC, snpEff, vcf      left-aligned (VCF)
 *     chr17:g.41209079_41209080dup     ClinVar: 17677                 MyVariant's own
 *   CFTR F508del
 *     chr7:g.117199645_117199647del    ClinVar, gnomAD, ExAC, snpEff  left-aligned
 *     chr7:g.117199646_117199648del    dbSNP: rs113993960             3'-most
 *
 * A lookup showed whichever record it happened to land on: no ClinVar entry
 * for rs80357906, no population frequency for "BRCA1 c.5266dup", no rsID for
 * F508del.
 *
 * The spellings are not guessed at. An indel can sit anywhere along the repeat
 * it lies in; the reference says how far it slides, and the two ends are the
 * left-aligned and the 3'-most placement. ClinVar's records get ids of
 * MyVariant's own making on top of those — the LEFT-aligned position carrying
 * ClinVar's un-shifted bases, or the word "dup" — which read literally are
 * other alleles (see reconcileClinvarAllele). Measured over ClinVar records in
 * BRCA1, BRCA2, TP53, MLH1 and APC: 80 of 80 duplications are filed as
 * "g.<left>_<left+1>dup" and 49 of 49 mis-filed insertions as
 * "g.<left>_<left+1>ins<3'-most bases>".
 *
 * Nothing is merged on the strength of a spelling. Each record found is
 * applied to the reference and must come out as the allele being looked up;
 * for a ClinVar block it is ClinVar's own HGVS inside the block that must,
 * whatever the id says.
 */

// Reference fetched either side of an indel to see how far it slides. The
// longest slide in the survey above was 14 bases.
const SIBLING_REFERENCE_PAD = 150;
// Wider events are structural; no source files those under several spellings.
const MAX_SIBLING_EVENT = 1000;

// The two ends of the stretch an insertion or deletion can slide along,
// { kind: 'ins', left: { pos, seq }, right: { pos, seq } } (inserted between
// pos and pos+1) or { kind: 'del', left: { start, end }, right: { start, end } }.
// `complete` is false when the slide ran off the window. Null for anything
// that is not an insertion, duplication or deletion the window can hold.
function indelPlacements(genomic, windowStart, seq) {
    const desc = parseGenomicHgvs(genomic);
    if (!desc || !['ins', 'dup', 'del'].includes(desc.type)) return null;
    // Refuses a description that does not fit the window or its own bases.
    if (applyGenomicHgvsToReference(desc, windowStart, seq) === null) return null;
    const anchored = vcfAllelesFromGenomicHgvs(desc, windowStart, seq);
    if (!anchored) return null;
    const base = p => seq[p - windowStart];
    let complete = true;
    if (desc.type === 'del') {
        const length = anchored.ref.length - 1;
        let start = anchored.pos + 1;
        while (base(start - 1) !== undefined && base(start - 1) === base(start + length - 1)) start -= 1;
        if (base(start - 1) === undefined) complete = false;
        const left = { start, end: start + length - 1 };
        start = anchored.pos + 1;
        while (base(start + length) !== undefined && base(start + length) === base(start)) start += 1;
        if (base(start + length) === undefined) complete = false;
        return { kind: 'del', chrom: desc.chrom, left, right: { start, end: start + length - 1 }, complete };
    }
    let pos = anchored.pos;
    let bases = anchored.alt.slice(1);
    while (base(pos) !== undefined && base(pos) === bases[bases.length - 1]) {
        bases = bases[bases.length - 1] + bases.slice(0, -1);
        pos -= 1;
    }
    if (base(pos) === undefined) complete = false;
    const left = { pos, seq: bases };
    pos = anchored.pos;
    bases = anchored.alt.slice(1);
    while (base(pos + 1) !== undefined && base(pos + 1) === bases[0]) {
        bases = bases.slice(1) + bases[0];
        pos += 1;
    }
    if (base(pos + 1) === undefined) complete = false;
    return { kind: 'ins', chrom: desc.chrom, left, right: { pos, seq: bases }, complete };
}

// Every id MyVariant may file the allele `genomic` under, in the order their
// blocks are preferred: the real spellings first, then the two ids that only
// ever carry a ClinVar block.
function siblingIdCandidates(genomic, windowStart, seq) {
    const placed = indelPlacements(genomic, windowStart, seq);
    if (!placed) return [];
    const { chrom, left, right } = placed;
    const ids = [];
    if (placed.kind === 'del') {
        const del = ({ start, end }) => (start === end ? `${chrom}:g.${start}del` : `${chrom}:g.${start}_${end}del`);
        ids.push(del(left), del(right));
    } else {
        const ins = (pos, bases) => `${chrom}:g.${pos}_${pos + 1}ins${bases}`;
        ids.push(ins(left.pos, left.seq), ins(right.pos, right.seq));
        // HGVS calls an insertion that repeats the bases before it a duplication.
        const length = right.seq.length;
        if (seq.slice(right.pos - length + 1 - windowStart, right.pos + 1 - windowStart) === right.seq) {
            ids.push(length === 1 ? `${chrom}:g.${right.pos}dup` : `${chrom}:g.${right.pos - length + 1}_${right.pos}dup`);
        }
        ids.push(ins(left.pos, right.seq), `${chrom}:g.${left.pos}_${left.pos + 1}dup`);
    }
    const seen = new Set();
    return ids.filter((id) => {
        const key = normalizedGenomicId(id);
        if (seen.has(key)) return false;
        seen.add(key);
        return true;
    });
}

/*
 * One protein name for an insertion or deletion, however it is spelled.
 *
 * An indel in a repeat can be written anywhere along it, and VEP's protein
 * name for it depends on where. Measured over 50 indels that can be written
 * more than one way, and some 500 of their spellings (each asked of VEP in turn):
 *
 *   - the coding name (c.) was the same at every spelling of every indel but
 *     one (HTT's CAG repeat, where RefSeq's transcript is not the genome's);
 *   - so was the protein name of every frameshift (9), and of every in-frame
 *     indel in a gene on the forward strand (14);
 *   - an in-frame insertion, duplication or deletion in a gene on the reverse
 *     strand was misnamed at some spellings in 13 of 27 cases. BRAF
 *     c.1794_1796dup, p.Thr599dup, is "p.Thr599_Val600insTer" — an inserted
 *     stop — when written at the 3'-most genomic position. The duplication of
 *     NRAS codon 12 is "p.Val14delinsGlyPhe" in the very spelling Ensembl's
 *     own recoder gives it (g.115258746_115258748dup), which is the one this
 *     page asked VEP by. KRAS c.34_36dup came out as p.Val14dup; the CDKN2A
 *     24-base duplication has no protein name at 16 of its 50 spellings; the
 *     PHOX2B and ARX polyalanine expansions are misnamed when VEP is asked by
 *     their very names;
 *   - on the reverse strand the left-aligned spelling — what a VCF holds —
 *     was named right every time. It is where HGVS puts the change on such a
 *     transcript (its 3' end is the genome's left), so VEP has nothing to
 *     shift.
 *
 * VEP's own shifting options (shift_3prime, shift_genomic) change none of it.
 *
 * So the protein names VEP gives on reverse-strand transcripts are taken from
 * its answer for the left-aligned spelling: a row that answer names replaces
 * the row in hand (reverseStrandRowsFrom). Nothing else is. Asking about the
 * whole allele that way, as this first did, was wrong, because VEP works out
 * the effect and the protein name from the bases it is given:
 *
 *   - on the forward strand the left-aligned spelling is the 5'-most. BRCA2
 *     c.6842_6844dup sits on the first bases of exon 12 and left-aligned falls
 *     in the intron before it: "splice_region_variant, intron_variant", no
 *     protein name, where the spelling the lookup has (p.Gly2281dup,
 *     inframe_insertion) is right. (Found in review.) Forward-strand rows are
 *     what they always were: VEP's for the spelling in hand;
 *   - on the reverse strand it can fall on the splice donor at the end of an
 *     exon. KRAS c.109_111dup has no protein name at any spelling and is an
 *     "inframe_insertion" at all of them but the left-aligned one, where it is
 *     a "splice_donor_variant". A reverse-strand row the left-aligned answer
 *     has no protein name for is VEP's for the spelling in hand too.
 *
 * Working the left-aligned spelling out takes the reference around the indel,
 * which the lookup reads anyway (gatherAlleleRecords, the same window).
 */

// Can VEP's protein name for this allele depend on its spelling? An insertion,
// duplication or deletion of a whole number of codons, bases given — or a
// replacement that changes the length by one: "g.140453142delinsGTAG" is the
// insertion of TAG after the G it keeps (see leftAlignedSpelling).
function inFrameIndel(genomic) {
    const desc = parseGenomicHgvs(genomic);
    if (!desc || !['ins', 'dup', 'del', 'delins'].includes(desc.type)) return false;
    const change = netLengthChange(desc);
    return Boolean(change) && change % 3 === 0;
}

// The allele `genomic` written left-aligned: '' when that is how it is written
// already — or when it has one spelling only, a replacement in earnest — and
// null when the window cannot say (not an indel it holds, or one that slides
// off its edge).
function leftAlignedSpelling(genomic, windowStart, seq) {
    const desc = parseGenomicHgvs(genomic);
    if (desc && desc.type === 'delins') {
        // An insertion or a deletion written as a replacement is put in its
        // own notation first: what is left once the bases both sides share
        // are taken off either end.
        if (applyGenomicHgvsToReference(desc, windowStart, seq) === null) return null;
        const anchored = vcfAllelesFromGenomicHgvs(desc, windowStart, seq);
        if (!anchored) return null;
        let { pos, ref, alt } = anchored;
        while (ref.length && alt.length && ref[ref.length - 1] === alt[alt.length - 1]) {
            ref = ref.slice(0, -1);
            alt = alt.slice(0, -1);
        }
        while (ref.length && alt.length && ref[0] === alt[0]) {
            ref = ref.slice(1);
            alt = alt.slice(1);
            pos += 1;
        }
        if (ref.length && alt.length) return '';
        if (!ref.length && !alt.length) return null;
        let plain;
        if (!ref.length) plain = `${desc.chrom}:g.${pos - 1}_${pos}ins${alt}`;
        else plain = ref.length === 1 ? `${desc.chrom}:g.${pos}del` : `${desc.chrom}:g.${pos}_${pos + ref.length - 1}del`;
        const left = leftAlignedSpelling(plain, windowStart, seq);
        return left === null ? null : (left || plain);
    }
    const placed = indelPlacements(genomic, windowStart, seq);
    if (!placed || !placed.complete) return null;
    const { chrom, left } = placed;
    let spelled;
    if (placed.kind === 'del') {
        spelled = left.start === left.end ? `${chrom}:g.${left.start}del` : `${chrom}:g.${left.start}_${left.end}del`;
    } else {
        spelled = `${chrom}:g.${left.pos}_${left.pos + 1}ins${left.seq}`;
    }
    return normalizedGenomicId(spelled) === normalizedGenomicId(genomic) ? '' : spelled;
}

// What is said of an allele whose left-aligned spelling could not be worked
// out: asked as it is spelled, and — where its protein names depend on that —
// not checked. (A replacement is only ever looked into: it is left as it was.)
function uncheckedVepSpelling(genomic) {
    const desc = parseGenomicHgvs(genomic);
    return { askedBy: genomic, checked: Boolean(desc) && desc.type === 'delins' };
}

/*
 * The spelling VEP is asked by for the reverse-strand transcripts of the
 * allele `genomic`: { askedBy, checked }.
 * `checked` is false when the allele is one whose protein name depends on its
 * spelling and the left-aligned spelling could not be worked out (reference
 * unavailable, event too wide): the protein names VEP gives on reverse-strand
 * transcripts for the spelling in hand are then not shown as fact
 * (reverseStrandRowsFrom). Never rejects.
 */
async function vepSpellingFor(genomic, fetchReference = fetchIdentityReference) {
    if (!inFrameIndel(genomic)) return { askedBy: genomic, checked: true };
    const desc = parseGenomicHgvs(genomic);
    if (desc.end - desc.start > MAX_SIBLING_EVENT) return uncheckedVepSpelling(genomic);
    // (The window gatherAlleleRecords reads, so that one request serves both.)
    const windowStart = Math.max(1, desc.start - SIBLING_REFERENCE_PAD);
    let seq = null;
    try {
        seq = await fetchReference(desc.chrom, windowStart, desc.end + SIBLING_REFERENCE_PAD);
    } catch (err) {
        console.warn('Reference sequence unavailable for the left-aligned spelling', err);
    }
    const left = seq ? leftAlignedSpelling(genomic, windowStart, seq) : null;
    return left === null ? uncheckedVepSpelling(genomic) : { askedBy: left || genomic, checked: true };
}

// VEP's rows with the protein names that cannot be relied on taken out: those
// on reverse-strand transcripts (see above). The coding name stays — it does
// not depend on the spelling.
function withoutUncheckedProteinNames(rows) {
    return (rows || []).map(row => (row.source === 'vep' && row.strand === -1 && row.protein
        ? { ...row, protein: '', proteinAccession: '', proteinWithheld: true }
        : row));
}

/*
 * `rows` with the protein names of VEP's reverse-strand ones settled against
 * `leftAlignedRows`, its answer for the left-aligned spelling (null: none):
 *
 *   - a row whose transcript has a protein name in that answer is replaced by
 *     the row there — the name, and the effect worked out with it;
 *   - any other row loses the protein name it has, if it has one, and keeps
 *     the rest: the name could not be confirmed.
 *
 * A row is replaced only for a protein NAME, because the left-aligned spelling
 * is not the better one to ask about the effect by. At the end of an exon it
 * can fall on the splice donor: KRAS c.109_111dup, one more Glu37 before an
 * untouched "gt", is "c.110_111+1dup" with no protein name at any spelling,
 * "inframe_insertion, splice_region_variant" as the lookup spells it and
 * "splice_donor_variant" left-aligned. Such a row stays as it was. (Six of 31
 * exon-edge indels asked about were like it; in the other 25 the left-aligned
 * answer had the name, and it was the right one.)
 *
 * Forward-strand rows and rows from other sources are returned as they are.
 * Returns { rows, replaced, withheld }: whether a row was taken from the
 * left-aligned answer, and whether a name was taken away.
 */
function reverseStrandRowsFrom(rows, leftAlignedRows) {
    const bare = accession => String(accession || '').toUpperCase();
    let replaced = false;
    const out = (rows || []).map((row) => {
        if (row.source !== 'vep' || row.strand !== -1) return row;
        const named = (leftAlignedRows || []).find(other => other.source === 'vep' && other.strand === -1 && other.protein
            && bare(other.transcript) === bare(row.transcript));
        if (!named) return withoutUncheckedProteinNames([row])[0];
        replaced = true;
        return named;
    });
    return { rows: out, replaced, withheld: out.some(row => row.proteinWithheld) };
}

// Positional bookkeeping every record carries; it describes the id, not the
// allele, and is never a reason to say a record "holds something".
const RECORD_BOOKKEEPING = new Set(['chrom', 'hg19', 'hg38', 'observed', 'query']);

// The blocks of `record` that are about the allele `genomic`.
function blocksForAllele(record, genomic, windowStart, seq) {
    const literal = sameGenomicAllele(record?._id, genomic, windowStart, seq) === true;
    const blocks = {};
    for (const [key, value] of Object.entries(record || {})) {
        if (key.startsWith('_') || RECORD_BOOKKEEPING.has(key)) continue;
        if (key !== 'clinvar') {
            // vcf, snpEff, frequencies, dbSNP: computed from the id, or joined on it.
            if (literal) blocks[key] = value;
            continue;
        }
        // ClinVar's block came with the ClinVar variant, so its own HGVS decides;
        // one that gives no GRCh37 HGVS is taken at its id's word.
        const kept = [].concat(value || []).filter((entry) => {
            const described = clinvarGenomicAllele({ clinvar: entry });
            return described ? sameGenomicAllele(described, genomic, windowStart, seq) === true : literal;
        });
        if (kept.length) blocks.clinvar = Array.isArray(value) ? kept : kept[0];
    }
    return blocks;
}

// "chr17:g.41209079_41209080insG (gnomAD, ExAC, snpEff, vcf), chr17:g.… (ClinVar)"
function describeSiblingBlocks(added) {
    const label = key => ({
        clinvar: 'ClinVar', dbsnp: 'dbSNP', snpeff: 'snpEff', cadd: 'CADD', dbnsfp: 'dbNSFP', cosmic: 'COSMIC',
        gnomad_exome: 'gnomAD', gnomad_genome: 'gnomAD', exac: 'ExAC', exac_nontcga: 'ExAC'
    })[key] || key;
    return Object.entries(added || {})
        .map(([id, keys]) => `${id} (${Array.from(new Set(keys.map(label))).join(', ')})`)
        .join(', ');
}

// MyVariant's records for several ids in one request (a form-encoded POST: no
// CORS preflight). Ids it does not hold are left out.
async function fetchMyVariantRecords(ids) {
    if (!ids.length) return [];
    const response = await fetchWithTimeout('https://myvariant.info/v1/variant', {
        method: 'POST',
        headers: { 'Content-Type': 'application/x-www-form-urlencoded' },
        body: `ids=${encodeURIComponent(ids.join(','))}`
    }, API_TIMEOUT_MS.myvariant);
    if (!response.ok) {
        const err = new Error(`MyVariant.info batch request failed (${response.status})`);
        err.status = response.status;
        throw err;
    }
    const data = await response.json();
    return (Array.isArray(data) ? data : []).filter(r => r && r._id && !r.notfound).map(withoutUnusableBlocks);
}

// The record's vcf block in the spelling VCF-derived resources file an indel
// under. MyVariant writes the block for the id it sits under, so the record
// under an indel's 3'-most id is anchored there: F508del reached through
// rs113993960 or its HGVS g. name carried 7-117199645-TCTT-T, and 185delAG
// 17-41276046-TCT-T. gnomAD v4.1 holds both left-aligned (7-117199644-ATCT-A,
// 17-41276044-ACT-A) and answered "Not found" for each; the gnomAD v2 link
// opened a "variant not found" page. Returns the re-anchored block, or null
// when the block is left-aligned already, is not an indel, or is not `genomic`.
function leftAlignedVcfBlock(vcf, genomic, windowStart, seq) {
    const desc = parseGenomicHgvs(genomic);
    const ref = String(vcf?.ref || '').toUpperCase();
    const alt = String(vcf?.alt || '').toUpperCase();
    const pos = Number(vcf?.position ?? vcf?.pos);
    if (!desc || !seq || !Number.isInteger(pos) || ref.length === alt.length
        || !/^[ACGT]+$/.test(ref) || !/^[ACGT]+$/.test(alt)) return null;
    const anchored = vcfAllelesFromGenomicHgvs(desc, windowStart, seq);
    if (!anchored) return null;
    const wanted = leftNormalizeVcfAlleles(anchored.pos, anchored.ref, anchored.alt, windowStart, seq);
    const filed = leftNormalizeVcfAlleles(pos, ref, alt, windowStart, seq);
    const same = (a, b) => Number(a.pos) === Number(b.pos) && a.ref === b.ref && a.alt === b.alt;
    // The block must be this allele's, and the window must not have run out.
    if (!same(wanted, filed) || Number(wanted.pos) <= windowStart) return null;
    if (same(wanted, { pos, ref, alt })) return null;
    return { ...vcf, position: String(wanted.pos), ref: wanted.ref, alt: wanted.alt };
}

/*
 * `primary` — the record the lookup has (null when MyVariant holds none under
 * the id asked for) — with every block MyVariant files for the same allele
 * under another id added. Returns { record, status, added, asked, detail }:
 *
 *   'not-needed'  not an indel: one spelling, one record
 *   'none'        the other ids hold nothing more for this allele
 *   'merged'      `added` maps each contributing id to the blocks taken from it
 *   'unverified'  could not be checked (reference or MyVariant unavailable)
 *
 * A block the primary already has is never replaced. Never throws.
 * `fetchReference` and `fetchRecords` are injectable for the test suite.
 *
 * With the reference in hand, the record's vcf block is also re-anchored to the
 * left-aligned spelling when it is filed under another (leftAlignedVcfBlock):
 * `vcfRespelled` is then true and the block as MyVariant has it is kept in
 * `_vcf_as_filed`. That happens whatever became of the other ids — also when
 * MyVariant could not be asked about them — but not without the reference.
 */
async function gatherAlleleRecords(primary, genomic, fetchReference = fetchIdentityReference, fetchRecords = fetchMyVariantRecords) {
    const result = { record: primary, status: 'not-needed', added: {}, asked: [], detail: '' };
    const desc = parseGenomicHgvs(genomic);
    if (!desc || !['ins', 'dup', 'del'].includes(desc.type) || desc.end - desc.start > MAX_SIBLING_EVENT) return result;
    const windowStart = Math.max(1, desc.start - SIBLING_REFERENCE_PAD);
    let seq = null;
    try {
        seq = await fetchReference(desc.chrom, windowStart, desc.end + SIBLING_REFERENCE_PAD);
    } catch (err) {
        console.warn('Reference sequence unavailable for sibling ids', err);
    }
    if (!seq) return { ...result, status: 'unverified', detail: 'reference sequence unavailable' };
    // Whatever comes of the other ids, the vcf block is put in the left-aligned
    // spelling before the record is handed back.
    const leftAligned = (out) => {
        const vcf = leftAlignedVcfBlock(out.record?.vcf, genomic, windowStart, seq);
        return vcf
            ? { ...out, record: { ...out.record, vcf, _vcf_as_filed: out.record.vcf }, vcfRespelled: true }
            : out;
    };
    // The id the primary was actually fetched under is not asked for again. A
    // record re-keyed to ClinVar's allele was fetched under MyVariant's id for
    // it, not under the allele's own — which may well hold a record too.
    const fetched = normalizedGenomicId(primary?._myvariant_id || primary?._id);
    const asked = siblingIdCandidates(genomic, windowStart, seq).filter(id => normalizedGenomicId(id) !== fetched);
    if (!asked.length) return leftAligned({ ...result, status: 'none' });
    let records;
    try {
        records = await fetchRecords(asked);
    } catch (err) {
        console.warn('MyVariant sibling records unavailable', err);
        return leftAligned({ ...result, status: 'unverified', asked, detail: describeUpstreamFailure(err) });
    }
    const record = { ...(primary || { _id: genomic }) };
    const added = {};
    // In candidate order, so a real spelling's block is preferred to the same
    // block under an id of MyVariant's own making.
    for (const id of asked) {
        const sibling = records.find(r => normalizedGenomicId(r._id) === normalizedGenomicId(id));
        if (!sibling) continue;
        const blocks = blocksForAllele(sibling, genomic, windowStart, seq);
        const keys = Object.keys(blocks).filter(key => record[key] === undefined);
        for (const key of keys) record[key] = blocks[key];
        if (keys.length) added[sibling._id] = keys;
    }
    if (!Object.keys(added).length) return leftAligned({ ...result, status: 'none', asked });
    // Left in the raw JSON: which id each borrowed block is filed under.
    record._also_filed_under = added;
    return leftAligned({ record, status: 'merged', added, asked, detail: '' });
}

// POS/REF/ALT for the variant: the tuple's own when it carries alleles (a pasted
// row, a substitution), else the record's vcf block — with the position THAT
// block is anchored at. MyVariant anchors an indel on the base before the
// placement its id names, so its REF/ALT do not belong to the first base of the
// HGVS event, which is what they used to be paired with: 5382insC, filed as
// 17-41209079-T-TG, was linked to SpliceAI as "chr17 41209082 T TG", and
// F508del typed as HGVS went to gnomAD as 7-117199645-ATCT-A (it is at 644).
// (A block filed under the 3'-most id is re-anchored: see leftAlignedVcfBlock.)
function tupleVcfAlleles(tuple, vcfData) {
    if (!tuple) return null;
    if (tuple.ref && tuple.alt) return { pos: String(tuple.pos), ref: tuple.ref, alt: tuple.alt };
    const ref = String(vcfData?.ref || '').toUpperCase();
    const alt = String(vcfData?.alt || '').toUpperCase();
    if (!/^[ACGTN]+$/.test(ref) || !/^[ACGTN]+$/.test(alt)) return null;
    const pos = vcfData.position ?? vcfData.pos ?? tuple.pos;
    return /^\d+$/.test(String(pos)) ? { pos: String(pos), ref, alt } : null;
}

// Build a gnomAD variant-browser URL from either raw token input (preferred) or
// a simple genomic substitution HGVS string.
// vcfData: optional annotation.vcf object {ref, alt, position} from myvariant.info —
// used to recover REF for MNVs where the delins gVariant notation drops the reference.
// resolvedAlleles: optional { chrom, pos, ref, alt } from resolveVcfAlleles(), which
// recovers VCF alleles for indels whose HGVS notation does not spell them out.
function buildGnomadVariantUrl(rawInput, gVariant, annotationId, vcfData, resolvedAlleles) {
    // gnomAD v2 has no mitochondrial variants (its page for one says so); the
    // page that exists is the mitochondrial call set's, under v4.
    const variantPage = (chrom, pos, ref, alt) => (isMitochondrialChromosome(chrom)
        ? gnomadMitochondrialUrl(gnomadMitochondrialId(pos, ref, alt))
        : `https://gnomad.broadinstitute.org/variant/${chrom}-${pos}-${ref}-${alt}?dataset=gnomad_r2_1`);
    if (resolvedAlleles && resolvedAlleles.chrom && resolvedAlleles.pos && resolvedAlleles.ref && resolvedAlleles.alt) {
        const { chrom, pos, ref, alt } = resolvedAlleles;
        return variantPage(chrom, pos, ref, alt);
    }
    // Raw token input (e.g. "10 89692913 PTEN G GG") is preferred because it
    // preserves REF/ALT for indels even when gVariant is normalised to ins/delins.
    const tuple = buildVariantCoordinateTuple(rawInput, gVariant);
    if (tuple) {
        const chrom = tuple.chrom.replace(/^chr/i, '');
        const alleles = tupleVcfAlleles(tuple, vcfData);
        if (alleles) {
            return variantPage(chrom, alleles.pos, alleles.ref, alleles.alt);
        }
        if (isMitochondrialChromosome(chrom)) return '';
        // No alleles available — fall back to a region view spanning the variant so
        // the button still appears (and, for an indel, actually covers the event).
        const startNum = Number(tuple.start ?? tuple.pos);
        const endNum = Number(tuple.end ?? tuple.pos);
        return `https://gnomad.broadinstitute.org/region/${chrom}-${startNum}-${Math.max(startNum, endNum)}?dataset=gnomad_r2_1`;
    }
    // Fallback: use annotation/gVariant only for simple substitutions.
    const source = annotationId || gVariant || '';
    const m = String(source).match(/^chr([0-9XYMT]+):g\.(\d+)([A-Za-z-]+)>([A-Za-z-]+)$/i);
    if (!m) return '';
    return variantPage(m[1], m[2], m[3].toUpperCase(), m[4].toUpperCase());
}

// Build a UCSC Genome Browser link (hg19/GRCh37) centered on the variant, with a
// minimum 20-nt window (10 upstream, 9 downstream) that widens to keep a
// multi-base event and 10 nt of flank in view.
function buildUcscHg19Url(rawInput, gVariant, annotation) {
    const toUcscChrom = (chrom) => {
        if (!chrom) return '';
        const bare = String(chrom).trim().replace(/^chr/i, '').toUpperCase();
        if (!bare) return '';
        // UCSC uses chrM (not chrMT) for mitochondrial chromosome labels.
        const ucscBare = bare === 'MT' ? 'M' : bare;
        return `chr${ucscBare}`;
    };

    const toTwentyNtWindow = (start, end = start) => {
        const s = Number(start);
        const e = Number(end);
        if (!Number.isFinite(s) || !Number.isFinite(e)) return null;
        const lo = Math.min(s, e);
        const hi = Math.max(s, e);
        const center = Math.round((lo + hi) / 2);
        let winStart = Math.max(1, center - 10);
        let winEnd = winStart + 19;
        // Widen for multi-base events so the whole span plus flanks stays visible.
        if (lo - 10 < winStart) winStart = Math.max(1, lo - 10);
        if (hi + 10 > winEnd) winEnd = hi + 10;
        return { start: winStart, end: winEnd };
    };

    const buildUcscUrl = (region, highlightRegion) => {
        const qs = new URLSearchParams({ db: 'hg19', position: region });
        if (highlightRegion) {
            // UCSC highlight syntax: <db>.<chr>:<start>-<end>
            qs.set('highlight', `hg19.${highlightRegion}`);
        }
        return `https://genome.ucsc.edu/cgi-bin/hgTracks?${qs.toString()}`;
    };

    const tuple = buildVariantCoordinateTuple(rawInput, gVariant);
    if (tuple && tuple.chrom && tuple.pos) {
        const ucscChrom = toUcscChrom(tuple.chrom);
        const spanStart = Number(tuple.start ?? tuple.pos);
        const spanEnd = Number(tuple.end ?? tuple.pos);
        const win = toTwentyNtWindow(spanStart, spanEnd);
        if (ucscChrom && Number.isFinite(spanStart) && Number.isFinite(spanEnd) && win) {
            const region = `${ucscChrom}:${win.start}-${win.end}`;
            const highlightRegion = `${ucscChrom}:${Math.min(spanStart, spanEnd)}-${Math.max(spanStart, spanEnd)}`;
            return buildUcscUrl(region, highlightRegion);
        }
    }

    const hg19 = annotation?.hg19 || annotation?.dbsnp?.hg19;
    const chrom = annotation?.chrom || annotation?.cadd?.chrom || annotation?.dbsnp?.chrom;
    if (hg19?.start !== undefined && chrom) {
        const ucscChrom = toUcscChrom(chrom);
        const hStart = Number(hg19.start);
        const hEnd = Number(hg19.end ?? hg19.start);
        const win = toTwentyNtWindow(hStart, hEnd);
        if (ucscChrom && Number.isFinite(hStart) && Number.isFinite(hEnd) && win) {
            const region = `${ucscChrom}:${win.start}-${win.end}`;
            const hMin = Math.min(hStart, hEnd);
            const hMax = Math.max(hStart, hEnd);
            const highlightRegion = `${ucscChrom}:${hMin}-${hMax}`;
            return buildUcscUrl(region, highlightRegion);
        }
    }
    return '';
}

// Convert a triple‑letter amino acid change (e.g. VAL600GLU) to a single‑letter code (V600E).
// Accepts uppercase three‑letter codes and returns uppercase single‑letter code if mapping exists.
function tripleToSingle(prot) {
    if (!prot) return null;
    const m = prot.match(/^([A-Z]{3})(\d+)([A-Z]{3})$/);
    if (!m) return null;
    const aaSingle = {
        ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G',
        HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S',
        THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V'
    };
    const ref = aaSingle[m[1]];
    const pos = m[2];
    const alt = aaSingle[m[3]];
    if (ref && alt) return `${ref}${pos}${alt}`;
    return null;
}

function aaThreeToSingle(aa) {
    if (!aa) return null;
    const aaSingle = {
        ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G',
        HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S',
        THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V',
        TER: '*', STOP: '*'
    };
    return aaSingle[String(aa).toUpperCase()] || null;
}

// Convert a single-letter amino acid code to its three-letter form (Title case,
// e.g. 'G' -> 'Gly', '*' -> 'Ter'). Returns null for unknown codes.
function aaSingleToThree(aa) {
    const map = {
        A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly',
        H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser',
        T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Ter'
    };
    return map[String(aa || '').toUpperCase()] || null;
}

// Convert a 3-letter protein HGVS body (without "p.") to single-letter HGVS body.
// Handles substitutions, nonsense and common frameshift forms.
function convertProteinBodyToSingle(proteinBody) {
    if (!proteinBody) return null;
    const body = String(proteinBody).trim();

    // Frameshift with explicit downstream stop: Val133GlyfsTer47 -> V133Gfs*47
    let m = body.match(/^([A-Za-z]{3})(\d+)([A-Za-z]{3})fs(?:Ter|Stop|\*)(\d+)$/i);
    if (m) {
        const ref = aaThreeToSingle(m[1]);
        const alt = aaThreeToSingle(m[3]);
        if (ref && alt) return `${ref}${m[2]}${alt}fs*${m[4]}`;
    }

    // Frameshift without explicit alt amino acid: Arg97fsTer12 -> R97fs*12
    m = body.match(/^([A-Za-z]{3})(\d+)fs(?:Ter|Stop|\*)(\d+)$/i);
    if (m) {
        const ref = aaThreeToSingle(m[1]);
        if (ref) return `${ref}${m[2]}fs*${m[3]}`;
    }

    // Simple substitution / nonsense: Arg714Ter -> R714*
    m = body.match(/^([A-Za-z]{3})(\d+)([A-Za-z]{3}|Ter|Stop|\*)$/i);
    if (m) {
        const ref = aaThreeToSingle(m[1]);
        const alt = aaThreeToSingle(m[3]) || (m[3] === '*' ? '*' : null);
        if (ref && alt) return `${ref}${m[2]}${alt}`;
    }

    // In-frame deletions, duplications, insertions and delins (single residue or range):
    //   Lys18del -> K18del, Lys18_Arg20del -> K18_R20del,
    //   Lys18_Arg20delinsGlyPro -> K18_R20delinsGP, Met1? -> unchanged.
    // Replace each three-letter amino-acid token with its single-letter code while leaving
    // the del/dup/ins/delins keywords and positions intact. Only apply when the body actually
    // contains such a keyword and an amino-acid-plus-position token, to avoid touching other forms.
    if (/(?:del|dup|ins)/i.test(body) && /[A-Za-z]{3}\d/.test(body)) {
        const converted = body.replace(
            /Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Ter|Stop/gi,
            (token) => aaThreeToSingle(token) || token
        );
        if (converted !== body) return converted;
    }

    // Fallback to strict triple substitution converter.
    const compact = body.toUpperCase();
    return tripleToSingle(compact);
}

// Format a protein HGVS string to include the single-letter amino acid code in
// parentheses when a three-letter protein change is present.
// Example: "p.Val600Glu" -> "p.Val600Glu (p.V600E)".
function formatProteinDisplayWithSingleLetter(proteinHgvs) {
    if (!proteinHgvs) return '';
    const proteinText = String(proteinHgvs).trim();
    const proteinIndex = proteinText.toLowerCase().lastIndexOf('p.');
    if (proteinIndex === -1) return proteinText;
    const proteinBody = proteinText.slice(proteinIndex + 2).trim();
    const single = convertProteinBodyToSingle(proteinBody);
    if (!single) return proteinText;
    return `${proteinText} (p.${single})`;
}

function normaliseProteinForCivicMatch(proteinChange) {
    const proteinText = String(proteinChange || '').trim();
    if (!proteinText) return '';
    const proteinIndex = proteinText.toLowerCase().lastIndexOf('p.');
    const proteinBody = proteinIndex === -1 ? proteinText : proteinText.slice(proteinIndex + 2);
    const single = convertProteinBodyToSingle(proteinBody);
    return String(single || proteinBody)
        .replace(/^p\./i, '')
        .toUpperCase()
        .replace(/[^A-Z0-9*_]/g, '');
}

// Parse the affected residue range out of a protein HGVS body.
//
// Handles single- and three-letter codes across substitutions, nonsense,
// frameshifts, in-frame del/dup/ins/delins and extensions:
//   p.N1651Mfs*21             -> { start: 1651, end: 1651 }
//   p.Asn1651MetfsTer21       -> { start: 1651, end: 1651 }
//   p.L773_I774delinsF        -> { start: 773,  end: 774  }
//   p.Leu773_Ile774delinsPhe  -> { start: 773,  end: 774  }
//   p.Lys18del                -> { start: 18,   end: 18   }
// Returns null when no residue position can be read.
function parseProteinResidueRange(proteinChange) {
    const body = String(proteinChange || '').trim().replace(/^p\./i, '').replace(/[()]/g, '')
        // The count after a frameshift or extension is a length in residues.
        // Written "Ter74" it looks like a residue at position 74, and
        // p.Gln1756ProfsTer74 was resolved to "residues 74-1756": 47 kb of BRCA1.
        .replace(/(fs|ext)(?:Ter|Stop|\*|X)?-?\d*\??$/i, '$1');
    if (!body) return null;
    // A range is written "<aa><pos>_<aa><pos>"; take the first and last positions.
    const positions = body.match(/(?:[A-Za-z]{3}|[A-Za-z])(\d+)/g);
    if (!positions || positions.length === 0) return null;
    const nums = positions
        .map((tok) => Number((tok.match(/(\d+)$/) || [])[1]))
        .filter((n) => Number.isFinite(n) && n > 0);
    if (nums.length === 0) return null;
    // "fs*21" / "extTer5" trailing counts are lengths, not residue positions, and the
    // regex above cannot match them (they have no preceding amino-acid token), so the
    // remaining numbers are all genuine residue coordinates.
    return { start: Math.min(...nums), end: Math.max(...nums) };
}

// Map a residue range on a gene's canonical protein to GRCh37 genomic coordinates.
//
// Protein notation does not determine a nucleotide change — a frameshift such as
// p.N1651Mfs*21 can arise from many different indels, and Ensembl refuses these
// outright ("Frameshifts are not supported for HGVS protein input"). What *is*
// determined is the codon, so resolve that much and let the position-only cards
// (UCSC, ClinVar region, nearby variants) work instead of failing the whole lookup.
//
// Returns { chrom, start, end, transcript, protein } or null. Never throws.
async function resolveProteinCodonRegion(gene, startAa, endAa) {
    const safeGene = String(gene || '').trim();
    if (!/^[A-Za-z0-9][A-Za-z0-9._-]*$/.test(safeGene)) return null;
    if (!Number.isFinite(startAa) || !Number.isFinite(endAa) || startAa < 1 || endAa < startAa) return null;
    try {
        const lookupUrl = `https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/${encodeURIComponent(safeGene)}?expand=1&content-type=application/json`;
        const lookupRes = await fetchWithTimeout(lookupUrl, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.ensemblLookup);
        if (!lookupRes.ok) return null;
        const geneData = await lookupRes.json();
        const transcripts = Array.isArray(geneData?.Transcript) ? geneData.Transcript : [];
        const canonicalId = String(geneData?.canonical_transcript || '').split('.')[0];
        const canonical = transcripts.find((t) => t?.id === canonicalId && t?.Translation)
            || transcripts.find((t) => t?.is_canonical && t?.Translation)
            || transcripts.find((t) => t?.Translation);
        const translationId = canonical?.Translation?.id;
        if (!translationId) return null;
        // A residue past the end of the protein means the query does not belong to
        // this transcript; mapping it would silently point at the wrong locus.
        const proteinLength = Number(canonical.Translation.length);
        if (Number.isFinite(proteinLength) && endAa > proteinLength) return null;
        const region = await resolveTranslationRegion(translationId, startAa, endAa);
        return region && { ...region, transcript: canonical.id };
    } catch (err) {
        console.warn('Protein codon-region resolution failed', err);
        return null;
    }
}

// Where residues startAa..endAa of one Ensembl protein lie on GRCh37:
// { chrom, start, end, protein }, or null. Never throws.
async function resolveTranslationRegion(translationId, startAa, endAa) {
    const id = String(translationId || '').replace(/\.\d+$/, '');
    if (!/^ENSP\d+$/i.test(id)) return null;
    if (!Number.isFinite(startAa) || !Number.isFinite(endAa) || startAa < 1 || endAa < startAa) return null;
    try {
        const mapUrl = `https://grch37.rest.ensembl.org/map/translation/${encodeURIComponent(id)}/${startAa}..${endAa}?content-type=application/json`;
        const mapRes = await fetchWithTimeout(mapUrl, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.ensemblLookup);
        if (!mapRes.ok) return null;
        const mapData = await mapRes.json();
        const mappings = Array.isArray(mapData?.mappings) ? mapData.mappings : [];
        if (mappings.length === 0) return null;
        // A residue range spanning an intron maps to several blocks; take the full extent.
        const chrom = String(mappings[0].seq_region_name || '').replace(/^chr/i, '').toUpperCase();
        const starts = mappings.map((m) => Number(m.start)).filter(Number.isFinite);
        const ends = mappings.map((m) => Number(m.end)).filter(Number.isFinite);
        if (!/^[0-9XYMT]+$/.test(chrom) || starts.length === 0 || ends.length === 0) return null;
        return { chrom: `chr${chrom}`, start: Math.min(...starts), end: Math.max(...ends), protein: id };
    } catch (err) {
        console.warn('Translation-region resolution failed', err);
        return null;
    }
}

/*
 * A protein change named on a protein accession — "NP_004976.2:p.Gly12Ter".
 *
 * Everything that keeps a protein NAME from being shown as an allele nobody
 * chose (proteinNameReading) went through the gene symbol: that is how the
 * codon is found. An accession has none, so such a name still took the first
 * allele Ensembl listed — for p.Gly12Ter one of three, in an order that
 * changes from call to call.
 *
 * The codon can be found without the gene, and more exactly: Ensembl's answer
 * names the change on each protein it is the same change on, its own among
 * them ("ENSP00000256078.4:p.Gly12Ter"), and that protein's residues map to
 * the genome directly. This picks it: the Ensembl protein id in `alleles`
 * (the recoder's answer for `query`) that carries the very change asked for —
 * or the query's own accession where that is an Ensembl one. '' if none.
 */
function translationForProteinName(alleles, query) {
    const asked = splitTranscriptHgvs(String(query || ''));
    if (/^ENSP\d+/i.test(asked.transcript)) return asked.transcript.replace(/\.\d+$/, '').toUpperCase();
    const wanted = parseProteinChange(asked.change);
    const body = change => String(change || '').replace(/^p\.\(?|\)$/g, '').toLowerCase();
    for (const allele of alleles || []) {
        for (const value of [].concat((allele && allele.hgvsp) || [])) {
            const row = splitTranscriptHgvs(String(value));
            if (!/^ENSP\d+/i.test(row.transcript)) continue;
            const same = wanted
                ? sameProteinChange(parseProteinChange(row.change), wanted)
                : body(row.change) === body(asked.change);
            if (same) return row.transcript.replace(/\.\d+$/, '').toUpperCase();
        }
    }
    return '';
}

// Ensembl's answer says of this allele that it is the change `query` names, on
// the protein accession `query` names it on ("NP_004976.2:p.Tyr64Ter" among
// its hgvsp). A record of the allele need not say so itself: outside ClinVar,
// MyVariant's protein notations carry no accession to match one against.
function recoderAlleleNamesProtein(allele, query) {
    const asked = splitTranscriptHgvs(String(query || ''));
    if (!/^(?:[NXY]P_|ENSP)\d/i.test(asked.transcript)) return false;
    const wanted = parseProteinChange(asked.change);
    const body = change => String(change || '').replace(/^p\.\(?|\)$/g, '').toLowerCase();
    return [].concat((allele && allele.hgvsp) || []).some((value) => {
        const row = splitTranscriptHgvs(String(value));
        return sameTranscript(asked.transcript, row.transcript)
            && (wanted ? sameProteinChange(parseProteinChange(row.change), wanted) : body(row.change) === body(asked.change));
    });
}

// The symbol of the gene a protein accession belongs to, or ''. NCBI says for
// a RefSeq accession (one request); Ensembl for one of its own (the protein's
// transcript is named after the gene: "KRAS-004"). Never throws.
async function fetchGeneOfProteinAccession(accession) {
    const acc = String(accession || '').trim();
    try {
        if (/^[NXY]P_\d+(?:\.\d+)?$/i.test(acc)) {
            const res = await fetchWithTimeout(`https://api.ncbi.nlm.nih.gov/datasets/v2/gene/accession/${encodeURIComponent(acc)}`,
                { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.clinicalTranscripts);
            if (!res.ok) return '';
            const data = await res.json();
            const symbol = String(data?.reports?.[0]?.gene?.symbol || '');
            return /^[A-Za-z0-9][A-Za-z0-9._-]*$/.test(symbol) ? symbol : '';
        }
        if (/^ENSP\d+(?:\.\d+)?$/i.test(acc)) {
            const lookup = async (id) => {
                const res = await fetchWithTimeout(`https://grch37.rest.ensembl.org/lookup/id/${encodeURIComponent(id)}?content-type=application/json`,
                    { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.ensemblLookup);
                return res.ok ? res.json() : null;
            };
            const protein = await lookup(acc.replace(/\.\d+$/, ''));
            const transcript = protein && protein.Parent ? await lookup(protein.Parent) : null;
            const symbol = String((transcript && transcript.display_name) || '').replace(/-\d+$/, '');
            return /^[A-Za-z0-9][A-Za-z0-9._-]*$/.test(symbol) ? symbol : '';
        }
    } catch (err) {
        console.warn('Gene of protein accession could not be learned', err);
    }
    return '';
}

function findBestCivicEntryForProtein(entries, proteinChange) {
    if (!Array.isArray(entries) || entries.length === 0) return null;
    const normalisedProtein = normaliseProteinForCivicMatch(proteinChange);
    if (!normalisedProtein) return null;
    return entries.find((entry) => {
        const entryProtein = normaliseProteinForCivicMatch(entry?.protein_change);
        return entryProtein && (entryProtein === normalisedProtein
            || entryProtein.includes(normalisedProtein)
            || normalisedProtein.includes(entryProtein));
    }) || null;
}

function isTp53Gene(geneNames) {
    if (!geneNames) return false;
    return String(geneNames)
        .split(',')
        .map(g => g.trim().toUpperCase())
        .some(g => g === 'TP53');
}

async function fetchTp53MutationDatabase(payload) {
    const endpoint = getConfiguredApiEndpoint('TP53_API_ENDPOINT', '/api/tp53');
    if (!endpoint) return null;
    const response = await fetchWithTimeout(endpoint, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(payload || {})
    }, API_TIMEOUT_MS.tp53);
    if (!response.ok) {
        const text = await response.text();
        throw new Error(`TP53 endpoint failed (${response.status}): ${text}`);
    }
    const data = await response.json();
    if (!data?.selection) throw new Error('TP53 proxy did not report allele identity');
    return data;
}

const TP53_MATCH_LABELS = {
    exact_genomic: 'Exact genomic allele', exact_cdna: 'Exact cDNA allele', same_protein: 'Same protein change',
    same_codon: 'Same codon', coordinate_only: 'Coordinate only'
};

function appendTp53Table(parent, rows, columns = null) {
    if (!rows.length) return;
    const table = document.createElement('table');
    if (columns) {
        const header = document.createElement('tr');
        for (const label of columns) {
            const th = document.createElement('th');
            th.scope = 'col';
            th.textContent = label;
            header.appendChild(th);
        }
        table.appendChild(header);
    }
    for (const [label, value, annotation] of rows) {
        const row = document.createElement('tr');
        const th = document.createElement('th');
        th.scope = 'row';
        th.textContent = label;
        const td = document.createElement('td');
        td.textContent = value;
        if (annotation) td.append(' ', annotation);
        row.append(th, td);
        table.appendChild(row);
    }
    parent.appendChild(table);
}

function appendTp53Source(parent, source) {
    if (!source) return;
    const note = appendEvidenceText(parent, `${source.method}. `);
    const url = safeUrl(source.url);
    if (url) appendEvidenceLink(note, `${source.name} ↗`, url);
}

function appendTp53PromoterActivity(parent, match, source) {
    const targets = Object.entries(match.ta_targets || {});
    const measured = value => value !== null && value !== undefined && String(value).trim() !== '' && Number.isFinite(Number(value));
    if (!targets.some(([, value]) => measured(value))) return;
    const details = appendEvidenceDetails(parent, 'Kato promoter activity');
    appendTp53Source(details, source);
    appendTp53Table(details, targets.map(([promoter, value]) => [promoter, measured(value) ? String(value) : 'Unavailable']),
        ['Promoter', 'Activity (% of wild type)']);
}

function appendTp53AssayComparison(parent, comparison) {
    if (!comparison?.studies?.length) return;
    const details = appendEvidenceDetails(parent, `Assay comparison · ${comparison.protein}`);
    if (comparison.studies.length > 1) appendEvidenceText(details, 'Endpoints and scales vary by study.');
    for (const study of comparison.studies) {
        const heading = document.createElement('h4');
        heading.className = 'evidence-heading';
        heading.textContent = study.study;
        details.appendChild(heading);
        const scope = study.scope === 'coding_construct' ? 'Coding construct' : 'Protein-level result';
        appendEvidenceText(details, `${scope} · ${study.variant}`);
        appendEvidenceText(details, study.system);
        appendEvidenceText(details, study.endpoint);
        if (study.comparator) appendEvidenceText(details, study.comparator);
        const results = [...study.measurements, ...(study.classifications || [])];
        appendTp53Table(details, results.map(({ label, value, units, source_records, interpretation, displayValue }) => {
            const formatted = displayValue ?? (Number.isFinite(value) ? String(Number(value.toFixed(3))) : value);
            const result = [formatted, units].filter(Boolean).join(' ');
            const records = source_records?.join(', ');
            const row = [label, records ? `${result} · ${records}` : result];
            if (interpretation?.label) {
                const badge = document.createElement('span');
                badge.className = 'tp53-assay-label';
                badge.dataset.tone = interpretation.tone;
                badge.textContent = interpretation.label;
                row.push(badge);
            }
            return row;
        }));
        for (const ranges of study.scoreRanges || []) appendEvidenceText(details, ranges, 'evidence-note tp53-assay-ranges');
        const links = document.createElement('div');
        links.className = 'evidence-links';
        for (const [label, value] of [
            ['Article', study.article], [study.dataLabel, study.dataUrl],
            ['Supplementary Table 3', study.supplementUrl], ['Correction', study.correctionUrl], [study.cutoffLabel, study.cutoffUrl]
        ]) {
            const url = safeUrl(value);
            if (url) appendEvidenceLink(links, `${label} ↗`, url);
        }
        details.appendChild(links);
    }
}

function tp53FunctionalClass(value) {
    const text = String(value ?? '').trim();
    if (/^(?:N\/?A|ND|-+)$/i.test(text)) return '';
    return /^unclass\.?$/i.test(text) ? 'Unclassified' : text;
}

function appendTp53Results(parent, data) {
    const { selection, matches = [], functional_sources: sources = {} } = data;
    if (!selection) {
        appendEvidenceText(parent, 'Allele identity is unavailable from the TP53 proxy.');
        return;
    }
    const exact = selection.status === 'exact' ? matches[0] : null;
    const usesLegacyAssayPanels = !data.assay_comparison?.includes_mutation_view;
    const known = value => value && !/^N\/?A$/i.test(value);
    appendEvidenceText(parent, data.note, 'evidence-heading');
    if (data.dataset_stale) appendEvidenceText(parent, 'Showing the last available TP53 dataset.');
    if (exact) {
        const compact = [exact.transcript_hgvs || exact.cdna_or_genomic, known(exact.ta_class) && `Yeast transactivation · ${exact.ta_class}`].filter(Boolean);
        if (compact.length) appendEvidenceText(parent, compact.join(' — '));
        const dominantNegativeClass = tp53FunctionalClass(exact.dne_class);
        const combinedClass = tp53FunctionalClass(exact.lof_class);
        appendEvidenceText(parent, `DNE · ${dominantNegativeClass || 'Unavailable'} | DNE/LOF class · ${combinedClass || 'Unavailable'}`);
        const occurrences = [exact.somatic_count && `Somatic · ${exact.somatic_count}`, exact.germline_count && `Germline · ${exact.germline_count}`].filter(Boolean);
        if (occurrences.length) appendEvidenceText(parent, `MutationView occurrences — ${occurrences.join(' | ')}`);
        const variant = appendEvidenceDetails(parent, 'Exact allele details');
        const allele = exact.matched_genomic_allele;
        appendTp53Table(variant, [
            ['MutationView ID', exact.mut_id], ['cDNA (dataset)', exact.transcript_hgvs || exact.cdna_or_genomic],
            ['Genomic allele', allele && `${allele.assembly} chr${allele.chrom}:${allele.pos} ${allele.ref}>${allele.alt}`],
            ['Protein', exact.protein], ['Location', exact.exon_intron], ['Effect', exact.effect],
            ['Type', exact.mutation_type], ['Effect group', exact.effect_group], ['Hotspot', exact.hotspot],
            ['CpG site', exact.cpg_site], ['Splice site', exact.splice_site], ['Residue function', exact.residue_function],
            ['Domain function', exact.domain_function], ['Structural motif', exact.structural_motif],
            ['Somatic occurrences', exact.somatic_count], ['Germline occurrences', exact.germline_count],
            ['TCGA/ICGC/GENIE count', exact.tcga_icgc_genie_count]
        ].filter(([, value]) => value || value === 0));
        if (usesLegacyAssayPanels) {
            appendTp53PromoterActivity(parent, exact, sources.transactivation);
            const cellular = [
                ['Giacomelli growth-suppression and dominant-negative class', combinedClass],
                ['Curated dominant-negative transactivation class', dominantNegativeClass]
            ].filter(([, value]) => value);
            if (cellular.length) {
                const details = appendEvidenceDetails(parent, 'Cellular functional classifications');
                if (combinedClass) appendTp53Source(details, sources.cellular_dne_lof);
                if (dominantNegativeClass) appendTp53Source(details, sources.dominant_negative);
                appendTp53Table(details, cellular);
            }
        }
        const predictions = [
            ['Structure-based computational prediction', exact.structural_class], ['Align-GVGD', exact.agvgd_class],
            ['SIFT', exact.sift_class], ['PolyPhen-2', exact.polyphen2], ['BayesDel', exact.bayes_del], ['REVEL', exact.revel]
        ].filter(([, value]) => known(value));
        if (predictions.length) {
            const details = appendEvidenceDetails(parent, 'Computational predictions');
            if (known(exact.structural_class)) appendTp53Source(details, sources.structure_prediction);
            appendTp53Table(details, predictions);
        }
        const splice = Object.entries(exact.splice_ai || {}).filter(([, value]) => value !== '' && value != null);
        if (splice.length) appendTp53Table(appendEvidenceDetails(parent, 'SpliceAI delta scores'), splice);
    }
    appendTp53AssayComparison(parent, data.assay_comparison);
    const related = exact ? matches.slice(1) : matches;
    const omitted = data.omitted_match_count || 0;
    if (related.length) {
        const details = appendEvidenceDetails(parent, `Other MutationView records (${related.length}${omitted ? ` of ${related.length + omitted}` : ''})`);
        for (const match of related) {
            const label = [TP53_MATCH_LABELS[match.match_type], match.transcript_hgvs || match.cdna_or_genomic, match.protein].filter(Boolean).join(' · ');
            if (usesLegacyAssayPanels && !exact && match.match_type === 'same_protein') {
                const entry = appendEvidenceDetails(details, label);
                if (match.ta_class) appendEvidenceText(entry, `Yeast transactivation · ${match.ta_class}`);
                appendTp53PromoterActivity(entry, match, sources.transactivation);
            } else {
                appendEvidenceText(details, label);
            }
        }
    }
    if (data.debug) {
        const details = appendEvidenceDetails(parent, 'Debug info');
        const pre = document.createElement('pre');
        pre.className = 'evidence-comment';
        pre.textContent = JSON.stringify(data.debug, null, 2);
        details.appendChild(pre);
    }
}

// Extract the numeric coordinate from a cDNA string (e.g. "c.1799T>A" -> 1799). If no
// numeric coordinate can be parsed, returns null. This helper ignores intronic
// suffixes (e.g. "+43", "-12") and simply extracts the first integer following
// the "c." prefix. When ranges are present (e.g. "c.178_186del"), the start
// coordinate is returned.
function parseCdnaCoordinate(cdna) {
    if (!cdna) return null;
    const m = String(cdna).match(/c\.\s*(-?\d+)/i);
    if (m) {
        const num = parseInt(m[1], 10);
        return isNaN(num) ? null : num;
    }
    return null;
}

// Extract the numeric residue position from a protein change string (e.g. "p.Val600Glu"
// or "Val600Glu" -> 600). Returns null when no position is found. The function
// ignores prefixes such as "p." and accepts both single and triple letter
// amino acid codes preceding and following the numeric portion.
function parseProteinCoordinate(prot) {
    if (!prot) return null;
    const p = String(prot).replace(/^p\./i, '');
    const m = p.match(/\D(\d+)/);
    if (m) {
        const num = parseInt(m[1], 10);
        return isNaN(num) ? null : num;
    }
    return null;
}

// HGVS identity includes the accession and the complete change, including UTR
// signs and REF/ALT. A search ranking is never evidence of allele identity.
function splitTranscriptHgvs(value) {
    const text = String(value || '').trim();
    const colon = text.indexOf(':');
    return {
        transcript: colon < 0 ? '' : text.slice(0, colon).replace(/\([^)]*\)/g, ''),
        change: (colon < 0 ? text : text.slice(colon + 1)).trim()
    };
}

function sameTranscript(requested, actual) {
    const a = String(requested || '').toUpperCase();
    const b = String(actual || '').toUpperCase();
    // An explicitly versioned accession must match that version.
    return /\.\d+$/.test(a) ? a === b : a === b.replace(/\.\d+$/, '');
}

function transcriptEffect(t) {
    if (t?.effect) return t.effect;
    const c = String(t?.cDNA || '');
    if (isNoncodingCdna(c) && /^c\.-\d/i.test(c)) return '5_prime_UTR_variant';
    if (isNoncodingCdna(c) && /^c\.\*/i.test(c)) return '3_prime_UTR_variant';
    if (/^n\./i.test(c)) return 'non_coding_transcript_variant';
    if (isNoncodingCdna(c) && /\d[+-]\d/.test(c)) return 'intron_variant';
    return '';
}

function isNoncodingCdna(cdna) {
    const c = String(cdna || '');
    if (/^n\./i.test(c)) return true;
    const m = c.match(/^c\.([*-]?\d+(?:[+-]\d+)?)(?:_([*-]?\d+(?:[+-]\d+)?))?/i);
    if (!m) return false;
    if (!m[2]) return /^[*-]/.test(m[1]) || /\d[+-]\d/.test(m[1]);
    // A range crossing the coding start/end can have a real protein effect.
    return (m[1].startsWith('-') && m[2].startsWith('-'))
        || (m[1].startsWith('*') && m[2].startsWith('*'));
}

// Only structured transcript records (VEP or snpEff) establish a c./p. pair.
// Recoder hgvsc/hgvsp and dbNSFP arrays are independent, even at equal lengths.
function transcriptsFromRecoderAllele(allele) {
    const values = allele?.hgvsc ? [].concat(allele.hgvsc) : [];
    return values.slice(0, 200).map(value => {
        const { transcript, change } = splitTranscriptHgvs(value);
        return { transcript, cDNA: change, protein: '', source: 'recoder' };
    });
}

// (`vep`: the answer the consequences came with. Rows of an answer Ensembl's
// archive gave say so — `archive: true` — see fetchVepHgvsHg19.)
function transcriptsFromVep(consequences, vep = null) {
    const archive = vep && vep.archive ? { archive: true } : {};
    return (consequences || []).filter(c => c?.hgvsc).map(c => {
        const sc = splitTranscriptHgvs(c.hgvsc);
        return {
            ...archive,
            transcript: sc.transcript || c.transcript_id || '',
            cDNA: sc.change,
            protein: splitTranscriptHgvs(c.hgvsp).change,
            proteinAccession: splitTranscriptHgvs(c.hgvsp).transcript,
            gene: c.gene_symbol || '',
            effect: (c.consequence_terms || []).join(', '),
            maneSelect: Boolean(c.mane_select),
            canonicalSource: c.canonical === 1 || c.canonical === 'YES',
            // (1 or -1: which strand the transcript is on. See vepSpellingFor.)
            strand: c.strand,
            source: 'vep'
        };
    });
}

// GRCh37 VEP's "canonical" flag can prefer an extended coding isoform (PTEN
// is one example). MANE is transcript metadata from the current gene record;
// no variant coordinates are transferred from that GRCh38 lookup.
const maneTranscriptCache = new Map();
const maneLookupFailedAt = new Map();
const MANE_RETRY_AFTER_MS = 60000;
function maneSelectAccessions(geneRecord) {
    const accessions = [];
    for (const transcript of geneRecord?.Transcript || []) {
        for (const mane of [].concat(transcript.MANE || [])) {
            if (mane.type !== 'MANE_Select') continue;
            if (mane.refseq_match) accessions.push(mane.refseq_match);
            if (mane.id) accessions.push(mane.version ? `${mane.id}.${mane.version}` : mane.id);
        }
    }
    return accessions;
}

/*
 * The gene's MANE Select transcript as [RefSeq accession, Ensembl accession];
 * [] when it has none or Ensembl cannot be asked. Cached per gene.
 *
 * Two small requests: the gene, for its canonical transcript (which is the
 * MANE Select where there is one), then that one transcript with its MANE
 * record. This used to be a single request for the gene "expanded" — every
 * transcript with every exon — which is 236 KB for BRCA1 and 818 KB for TTN,
 * took 18 s and 13 s when measured, and so ran into its 4 s deadline for
 * exactly the large, much-studied genes; the page then showed no "(MANE
 * Select)" and fell back to choosing a transcript by accession number.
 */
async function fetchManeSelectAccessions(gene) {
    const symbol = String(gene || '').trim().toUpperCase();
    if (!/^[A-Z][A-Z0-9-]*$/.test(symbol) || isChromosomeLikeGeneSymbol(symbol)) return [];
    // A lookup that has just failed is not started again straight away: the
    // result page asks for the label seconds after the name resolution did,
    // and waiting a second time on the same slow Ensembl only delays it.
    if (Date.now() - (maneLookupFailedAt.get(symbol) || 0) < MANE_RETRY_AFTER_MS) return [];
    if (!maneTranscriptCache.has(symbol)) {
        if (maneTranscriptCache.size >= 128) maneTranscriptCache.delete(maneTranscriptCache.keys().next().value);
        const lookup = async (path) => {
            // Each caller decides how long it will wait; the requests themselves
            // get Ensembl's slower pace (1.5-6 s for these was measured), so a
            // late answer still lands in the cache.
            const response = await fetchWithTimeout(`https://rest.ensembl.org/lookup/${path}content-type=application/json`,
                { headers: { Accept: 'application/json' } }, API_TIMEOUT_MS.ensemblLookup);
            if (!response.ok) throw new Error('MANE lookup unavailable');
            return response.json();
        };
        const pending = (async () => {
            try {
                const geneRecord = await lookup(`symbol/homo_sapiens/${encodeURIComponent(symbol)}?`);
                const canonical = String(geneRecord?.canonical_transcript || '').replace(/\.\d+$/, '');
                if (!/^ENST\d+$/.test(canonical)) return [];
                return maneSelectAccessions({ Transcript: [await lookup(`id/${canonical}?expand=1&mane=1&`)] });
            } catch {
                maneTranscriptCache.delete(symbol);
                maneLookupFailedAt.set(symbol, Date.now());
                return [];
            }
        })();
        maneTranscriptCache.set(symbol, pending);
    }
    return maneTranscriptCache.get(symbol);
}

/*
 * The transcript ClinVar names a gene's variants on, e.g. "NM_000314.8" — read
 * off the preferred names of the first ClinVar records MyVariant returns for
 * the gene. '' when they do not agree clearly enough to say.
 *
 * ClinVar names variants on MANE Select, so this is a second way to learn a
 * gene's standard transcript, from a service that answers in a fraction of a
 * second when Ensembl is taking several. Checked for 20 genes (BRCA1/2, TP53,
 * PTEN, EGFR, KRAS, CDKN2A, MUTYH, TTN, ...): the most used accession was the
 * MANE Select, version included, in all 20; the closest runner-up was KRAS4A
 * at 8 names to 17.
 */
async function fetchClinvarNamingTranscript(gene) {
    const symbol = String(gene || '').trim().toUpperCase();
    if (!/^[A-Z][A-Z0-9-]*$/.test(symbol)) return '';
    try {
        const q = `clinvar.gene.symbol:${symbol} AND _exists_:clinvar.rcv.preferred_name`;
        const url = `https://myvariant.info/v1/query?q=${encodeURIComponent(q)}&fields=clinvar.rcv.preferred_name&size=25`;
        const response = await fetchWithTimeout(url, {}, API_TIMEOUT_MS.clinvarNaming);
        if (!response.ok) return '';
        return clinvarNamingTranscript((await response.json())?.hits, symbol);
    } catch {
        return '';
    }
}

// The plurality accession among the records' preferred names for `gene`, when
// at least five records are named and three in five of them agree.
function clinvarNamingTranscript(hits, gene) {
    const counts = new Map();
    let named = 0;
    for (const hit of hits || []) {
        const accessions = new Set();
        for (const clinvar of [].concat(hit?.clinvar || [])) {
            for (const rcv of [].concat(clinvar?.rcv || [])) {
                const m = String(rcv?.preferred_name || '').match(/^(NM_\d+\.\d+)\(([A-Za-z0-9-]+)\):/);
                if (m && m[2].toUpperCase() === String(gene).toUpperCase()) accessions.add(m[1]);
            }
        }
        if (accessions.size) named += 1;
        for (const accession of accessions) counts.set(accession, (counts.get(accession) || 0) + 1);
    }
    const [top] = Array.from(counts.entries()).sort((a, b) => b[1] - a[1]);
    return top && named >= 5 && top[1] / named >= 0.6 ? top[0] : '';
}

/*
 * The transcripts clinical reporting counts a gene's variants on.
 *
 * MANE Select is one transcript per gene, and for some sixty genes it is not
 * the one the clinic counts on. MECP2 is reported on NM_004992 — T158M is
 * c.473C>T there and c.509C>T on MANE Select — NF1 on NM_000267, MUTYH on
 * NM_001128425. For exactly those genes MANE names a second transcript, MANE
 * Plus Clinical, and a coding name typed on the gene symbol may be counted on
 * either. NCBI's Datasets API lists both for a gene in one request of a few
 * tenths of a second (Ensembl's equivalent took 18 s for TTN and failed for
 * CDKN2A when measured).
 *
 * Resolves to { select: 'NM_…' | '', plusClinical: ['NM_…', …], refseqSelect }
 * — all empty for a gene NCBI does not know — or null when NCBI could not be
 * asked (which is not cached, and not tried again for a minute).
 *
 * `refseqSelect` is RefSeq's own pick, given where the gene has no transcript
 * tagged MANE Select. For CDKN2A, whose RefSeq record has moved a version on
 * from the one MANE was built with, that is all NCBI lists: the same
 * transcript, and enough to tell it from the Plus Clinical one.
 */
const clinicalTranscriptsCache = new Map();
const clinicalTranscriptsFailedAt = new Map();
function clinicalTranscriptsFromReport(data, gene) {
    const wanted = String(gene || '').toUpperCase();
    // A symbol search also returns genes that merely have it as an alias
    // ("TTN" brings TTR first): only the gene of that name counts.
    const products = [].concat(data?.reports || []).map(report => report?.product).filter(Boolean);
    const product = products.find(candidate => String(candidate?.symbol || '').toUpperCase() === wanted);
    // (`knownAs`: where the name is no gene's symbol, the genes NCBI answers
    // with are the ones it is another name for — KRAS2 brings KRAS, ABCC7
    // brings CFTR, MLL2 brings KMT2D and KMT2B. See geneGivenBesideCoordinates.)
    if (!product) {
        const knownAs = products.map(candidate => String(candidate.symbol || '')).filter(symbol => /^[A-Za-z0-9][A-Za-z0-9._-]*$/.test(symbol));
        return { select: '', selectEnsembl: '', plusClinical: [], refseqSelect: '', ensembl: [], knownAs: Array.from(new Set(knownAs)) };
    }
    const rows = category => [].concat(product.transcripts || [])
        .filter(t => String(t?.select_category || '').toUpperCase() === category
            && /^NM_\d+\.\d+$/.test(String(t?.accession_version || '')));
    const tagged = category => rows(category).map(t => String(t.accession_version));
    const select = tagged('MANE_SELECT')[0] || '';
    // MANE Select is one transcript with two names; NCBI gives Ensembl's too.
    const ensemblOf = row => (/^ENST\d+(?:\.\d+)?$/.test(String((row || {}).ensembl_transcript || '')) ? String(row.ensembl_transcript) : '');
    // (All of them by Ensembl's names, for records that know no other: see
    // proteinSubstitutionAlleles.)
    const standard = rows('MANE_SELECT').concat(select ? [] : rows('REFSEQ_SELECT'), rows('MANE_PLUS_CLINICAL'));
    return { select, selectEnsembl: ensemblOf(rows('MANE_SELECT')[0]),
        plusClinical: tagged('MANE_PLUS_CLINICAL'), refseqSelect: select ? '' : (tagged('REFSEQ_SELECT')[0] || ''),
        ensembl: Array.from(new Set(standard.map(ensemblOf).filter(Boolean).map(id => id.replace(/\.\d+$/, '')))),
        knownAs: [] };
}

/*
 * A gene named BESIDE coordinates — a row's gene column, "ATP6 m.8993T>G" —
 * does not place the allele: the coordinates do. Where Ensembl puts the allele
 * in transcripts of other genes only, the name given is another name for the
 * gene (KRAS2 for KRAS, ABCC7 for CFTR, ATP6 for MT-ATP6) or it is a slip, and
 * either way the allele's transcripts are the allele's. They used to be
 * dropped for not being the named gene's: "12 25398285 KRAS2 C CACC" came out
 * with its coding name and "p.: N/A · Effect: N/A", under "Gene: KRAS2", and
 * every gene-level source was asked about a gene called KRAS2.
 *
 * `given` is the name given, `genes` the genes of VEP's transcript rows for the
 * allele, `placed` the gene VEP's answer is about (resolveGeneSymbolFromVep),
 * `knownAs` the genes NCBI says the name is another name for (null: it could
 * not say). Returns null where the name is the allele's gene, or nothing says
 * otherwise; else { given, gene, alias }: `alias` when the name is another name
 * for `gene`, as far as anyone has said. The gene that takes the name's place
 * is one of `genes`: only then are there transcripts of it to show.
 */
function geneGivenBesideCoordinates(given, genes, placed, knownAs = null) {
    const name = String(given || '').trim().toUpperCase();
    const gene = String(placed || '').trim();
    const there = [].concat(genes || []).map(symbol => String(symbol || '').toUpperCase()).filter(Boolean);
    if (!name || there.includes(name)) return null;
    if (!gene || isChromosomeLikeGeneSymbol(gene) || !there.includes(gene.toUpperCase())) return null;
    const alias = gene.toUpperCase() === `MT-${name}`
        || [].concat(knownAs || []).some(symbol => String(symbol || '').toUpperCase() === gene.toUpperCase());
    return { given: String(given).trim(), gene, alias };
}
async function fetchClinicalTranscripts(gene) {
    const symbol = String(gene || '').trim().toUpperCase();
    if (!/^[A-Z][A-Z0-9-]*$/.test(symbol) || isChromosomeLikeGeneSymbol(symbol)) return null;
    if (Date.now() - (clinicalTranscriptsFailedAt.get(symbol) || 0) < MANE_RETRY_AFTER_MS) return null;
    if (!clinicalTranscriptsCache.has(symbol)) {
        if (clinicalTranscriptsCache.size >= 128) clinicalTranscriptsCache.delete(clinicalTranscriptsCache.keys().next().value);
        const pending = (async () => {
            try {
                const response = await fetchWithTimeout(
                    `https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/${encodeURIComponent(symbol)}/taxon/9606/product_report`,
                    { headers: { Accept: 'application/json' } }, API_TIMEOUT_MS.clinicalTranscripts);
                if (!response.ok) throw new Error('NCBI Datasets unavailable');
                return clinicalTranscriptsFromReport(await response.json(), symbol);
            } catch {
                clinicalTranscriptsCache.delete(symbol);
                clinicalTranscriptsFailedAt.set(symbol, Date.now());
                return null;
            }
        })();
        clinicalTranscriptsCache.set(symbol, pending);
    }
    return clinicalTranscriptsCache.get(symbol);
}

/*
 * The gene's MANE Select transcript for the "(MANE Select)" label on the
 * Variant card, as [RefSeq accession, Ensembl accession]; [] when neither
 * authority names one.
 *
 * Whichever answers first with one is taken. The label used to rest on
 * Ensembl's record alone, and every result is held for it (maneLabel): on a
 * day its gene lookup took 29 s, each lookup sat out those four seconds and
 * then came without the label, while NCBI's list answered in 0.3 s.
 */
async function maneSelectForLabel(gene, fetchMane = fetchManeSelectAccessions, fetchClinical = fetchClinicalTranscripts) {
    const named = (promise, read) => Promise.resolve().then(promise).then(read, () => []);
    const sources = [
        named(() => fetchMane(gene), list => (Array.isArray(list) ? list.filter(Boolean) : [])),
        named(() => fetchClinical(gene), clinical => (clinical && clinical.select
            ? [clinical.select, clinical.selectEnsembl].filter(Boolean) : []))
    ];
    return new Promise((resolve) => {
        let pending = sources.length;
        for (const source of sources) {
            source.then((accessions) => {
                pending -= 1;
                if (accessions.length) resolve(accessions);
                else if (!pending) resolve([]);
            });
        }
    });
}

/*
 * The RefSeq transcript a coding change named on `gene` is counted on:
 * { accession, basis, plusClinical } or null when no source can say in time.
 *
 * MANE Select has two authorities, Ensembl's record and NCBI's, and whichever
 * names it within a few seconds is taken. ClinVar's naming transcript stands
 * in when neither does, and after that they get the rest of the time allowed.
 *
 * `plusClinical` lists the gene's MANE Plus Clinical transcripts (see
 * fetchClinicalTranscripts): an array when NCBI has said — empty for most
 * genes — and null when it has not, which is not the same thing.
 */
async function standardTranscriptForGene(gene, fetchMane = fetchManeSelectAccessions, fetchNaming = fetchClinvarNamingTranscript,
    timing = { maneAlone: API_TIMEOUT_MS.maneBeforeClinvar, total: API_TIMEOUT_MS.maneForName, clinical: API_TIMEOUT_MS.clinicalForName },
    fetchClinical = fetchClinicalTranscripts) {
    const refseq = list => (list || []).find(a => /^NM_\d+\.\d+$/.test(a)) || '';
    const fromEnsembl = Promise.resolve().then(() => fetchMane(gene)).then(refseq, () => '');
    const clinical = Promise.resolve().then(() => fetchClinical(gene)).catch(() => null);
    const fromNcbi = clinical.then(answer => (answer && answer.select) || '');
    // The first of the two to name a transcript; '' once both have said none.
    const mane = new Promise((resolve) => {
        let left = 2;
        for (const source of [fromEnsembl, fromNcbi]) {
            source.then((accession) => {
                left -= 1;
                if (accession || left === 0) resolve(accession || '');
            });
        }
    });
    const naming = Promise.resolve().then(() => fetchNaming(gene)).catch(() => '');
    const within = (promise, ms) => settledWithin(promise, ms, 'slow').catch(() => '');
    const started = Date.now();
    const left = () => Math.max(0, timing.total - (Date.now() - started));
    const settle = async () => {
        const authoritative = await within(mane, timing.maneAlone);
        if (authoritative) return { accession: authoritative, basis: `the MANE Select transcript of ${gene}` };
        const named = await within(naming, left());
        if (named) return { accession: named, basis: `the transcript ClinVar names ${gene} variants on` };
        const late = await within(mane, left());
        if (late) return { accession: late, basis: `the MANE Select transcript of ${gene}` };
        // Nobody named a MANE Select transcript. RefSeq's own pick, if NCBI gave one.
        const listed = await within(clinical, 0);
        return listed && listed.refseqSelect
            ? { accession: listed.refseqSelect, basis: `the RefSeq Select transcript of ${gene}` }
            : null;
    };
    const standard = await settle();
    if (!standard) return null;
    // NCBI was asked at the start; if it has not answered within its own
    // allowance by now, the name goes on without knowing.
    const allowance = Math.max(0, (timing.clinical ?? timing.maneAlone) - (Date.now() - started));
    const answer = await settledWithin(clinical, allowance, 'slow').catch(() => null);
    const bare = accession => String(accession).replace(/\.\d+$/, '');
    return {
        ...standard,
        plusClinical: answer ? answer.plusClinical.filter(accession => bare(accession) !== bare(standard.accession)) : null
    };
}

/*
 * Which transcript a coding name typed on a gene symbol is read on. `hits` is
 * what MyVariant holds under the name, on any transcript, best claim first;
 * `standard` is standardTranscriptForGene()'s answer.
 *
 * A name a record carries on one of the gene's clinical transcripts is that
 * variant: MANE Select first, then MANE Plus Clinical. "MECP2 c.473C>T" is on
 * no record on MANE Select — the base there is not even C — and is T158M on
 * the Plus Clinical transcript; "NF1 c.6789_6792del" is a well-known
 * pathogenic deletion on NM_000267 and, read on MANE Select, four other bases
 * nobody has reported. With no record on any of them the name is read on MANE
 * Select, and the Plus Clinical transcripts are what to try if it does not
 * fit there.
 *
 * When NCBI has not said whether the gene has a Plus Clinical transcript
 * (`plusClinical` null) and no record carries the name on MANE Select, a
 * record that carries it on another transcript is all there is to go by, and
 * is taken — the oldest transcript first, as before this rule existed.
 *
 * Returns { accession, basis, hit, alternatives, untried }:
 *   hit           the record that is this change on that transcript, or null
 *   alternatives  other transcripts on which the name is, or would be, another
 *                 variant, for the card to offer:
 *                 [{ accession, kind: 'select' | 'plus' | 'listed', known }]
 *   untried       Plus Clinical transcripts to fall back on (no record anywhere)
 */
function chooseNameReading(hits, gene, change, standard) {
    const bare = accession => String(accession || '').replace(/\.\d+$/, '');
    const pool = hits || [];
    const recordOn = accession => pool.find(candidate => hitMatchesVariantQuery(candidate, `${bare(accession)}:${change}`)) || null;
    const readings = [{ accession: standard.accession, basis: standard.basis, kind: 'select' }]
        .concat((standard.plusClinical || []).map(accession => (
            { accession, basis: `a MANE Plus Clinical transcript of ${gene}`, kind: 'plus' })))
        .map(reading => ({ ...reading, hit: recordOn(reading.accession) }));
    // The best-claimed record that carries the name on some other transcript.
    const clinical = new Set(readings.map(reading => bare(reading.accession)));
    let listed = null;
    for (const hit of pool) {
        if (readings.some(reading => reading.hit === hit)) continue;
        const accession = transcriptsNamingChange(hit, change).find(candidate => !clinical.has(bare(candidate)));
        if (accession) {
            listed = { accession, kind: 'listed', hit,
                basis: `a transcript ClinVar lists this name on (whether ${gene} is reported on it could not be learned)` };
            break;
        }
    }
    let chosen = readings.find(reading => reading.hit) || null;
    if (!chosen && standard.plusClinical === null && listed) chosen = listed;
    if (!chosen) chosen = readings[0];
    const sameVariant = other => Boolean(chosen.hit && other.hit && normalizedGenomicId(chosen.hit._id) === normalizedGenomicId(other.hit._id));
    // What else the name could have been. MANE Select is always worth naming
    // when the name was read elsewhere; a Plus Clinical transcript when a
    // record shows the name on it — or when NO record decided the reading,
    // because then the name may just as well be counted there: a deletion
    // names no bases and "fits" MANE Select whatever was meant, and
    // "NF1 c.6789_6792del", with MyVariant's search not answering, came out as
    // four other bases on MANE Select without a word; and a record on some
    // further transcript only when no record backs the reading chosen — once
    // the name is a known variant on a transcript the gene is reported on, its
    // namesakes on minor isoforms are noise ("MECP2 c.473C>T" is also a benign
    // variant on NM_001316337, which is where the old hint used to send people).
    const alternatives = readings.concat(listed && !chosen.hit ? [listed] : [])
        .filter(other => other !== chosen && !sameVariant(other))
        .filter(other => other.kind === 'select' || other.hit || (!chosen.hit && other.kind === 'plus'))
        .map(other => ({ accession: other.accession, kind: other.kind, known: Boolean(other.hit),
            ...(other.hit ? { hitId: other.hit._id, inClinvar: Boolean(other.hit.clinvar) } : {}) }));
    return {
        accession: chosen.accession,
        basis: chosen.basis,
        hit: chosen.hit,
        alternatives,
        untried: chosen.hit ? [] : readings.slice(1).map(reading => reading.accession)
    };
}

// The RefSeq transcripts on which a record carries exactly this coding change,
// oldest accession first ("NM_004992.4" before "NM_001316337.2").
function transcriptsNamingChange(hit, change) {
    const wanted = String(change || '').toLowerCase();
    const values = [].concat(hit?.clinvar?.hgvs?.coding || []);
    for (const ann of [].concat(hit?.snpeff?.ann || [])) {
        if (ann?.feature_id && ann?.hgvs_c) values.push(`${ann.feature_id}:${ann.hgvs_c}`);
    }
    const number = accession => Number((accession.match(/^NM_0*(\d+)/i) || [])[1] || Infinity);
    const found = new Map();
    for (const value of values) {
        const h = splitTranscriptHgvs(value);
        if (!/^NM_\d+/i.test(h.transcript) || h.change.toLowerCase() !== wanted) continue;
        const key = h.transcript.replace(/\.\d+$/, '').toUpperCase();
        const version = Number((h.transcript.match(/\.(\d+)$/) || [])[1] || 0);
        if (!found.has(key) || version > found.get(key).version) found.set(key, { accession: h.transcript, version });
    }
    return Array.from(found.values()).map(entry => entry.accession).sort((a, b) => number(a) - number(b));
}

/*
 * What the Variant card says about the transcript a gene-symbol coding name
 * was read on, when that needs saying — which is whenever it is not simply
 * "MANE Select, and nothing else to choose from":
 *
 *   { text, links: [{ variant, lead }] }   or null when nothing needs saying
 *
 * `text` states the reading; each link offers another one ("lead" is the
 * sentence that introduces it). `reading` is { typed, change, accession, basis,
 * select, alternatives, rejected } as the lookup records it.
 */
/*
 * What else a name could have been, when ClinVar's own name for a variant
 * settled it: the gene's other clinical transcripts on which ANOTHER record
 * carries the same name, and MANE Select in any case.
 *
 * "MECP2 c.916C>T" is ClinVar's name for p.Arg306Ter on MANE Select — and, on
 * the Plus Clinical transcript every clinic letter counts on, for R306C. The
 * first was shown with nothing to say there was a second. (Found in review.)
 * `settled` is { accession, change, hitId }.
 */
function settledNameAlternatives(hits, settled, select, plusClinical) {
    const bare = accession => String(accession || '').replace(/\.\d+$/, '');
    const settledId = normalizedGenomicId(settled.hitId);
    const out = [];
    const consider = (accession, kind) => {
        if (!accession || bare(accession) === bare(settled.accession) || out.some(o => bare(o.accession) === bare(accession))) return;
        const other = (hits || []).find(hit => normalizedGenomicId(hit._id) !== settledId
            && hitMatchesVariantQuery(hit, `${bare(accession)}:${settled.change}`));
        if (kind === 'select' || other) {
            out.push({ accession, kind, known: Boolean(other),
                ...(other ? { hitId: other._id, inClinvar: Boolean(other.clinvar) } : {}) });
        }
    };
    consider(select, 'select');
    for (const accession of plusClinical || []) consider(accession, 'plus');
    return out;
}

/*
 * The other readings of a name that are worth offering, once the variant is
 * resolved and its name on each transcript is known (`rows`).
 *
 * A gene's two clinical transcripts number most of it alike: every KRAS name
 * up to exon 4, every NF1 name before the exon only one of them has. There
 * the name is the same variant whichever was meant, and offering the other
 * transcript ("KRAS c.34_36dup … If the MANE Plus Clinical transcript was
 * meant, look up NM_033360.4:c.34_36dup") suggested a choice where there is
 * none. The rows say so: the variant carries the same name on both.
 *
 * Where they cannot say — no row for one of the two — "another variant" is
 * kept only for two substitutions, which under two ids are two variants. An
 * indel is filed under whatever spelling its source used, so two records of
 * one indel are possible; that reading is then offered without the claim.
 *
 * And a namesake on some further transcript (kind 'listed') is offered only
 * while the name is not a known variant where it was read. That was judged
 * before the lookup, by whether a record carries the NAME there — and a name
 * Ensembl re-spells is on no record as typed: "BRCA1 c.5265_5266insC" is
 * c.5266dup, ClinVar 17677, and was shown with "If another transcript was
 * meant, look up NM_001407610.1:c.5265_5266insC". `onRecord` says how it
 * turned out: the variant shown has a ClinVar entry.
 */
function namesakesGivenRows(reading, rows, { onRecord = false } = {}) {
    if (!reading || !Array.isArray(reading.alternatives)) return [];
    const bare = accession => String(accession || '').replace(/\.\d+$/, '').toUpperCase();
    const nameOn = accession => {
        const row = (rows || []).find(t => t && t.cDNA && bare(t.transcript) === bare(accession));
        return row ? normalizeCdnaForMatch(row.cDNA) : '';
    };
    const mine = nameOn(reading.accession);
    const substitution = id => (parseGenomicHgvs(normalizedGenomicId(id)) || {}).type === 'sub';
    return reading.alternatives.flatMap((other) => {
        if (other.kind === 'listed' && onRecord) return [];
        const theirs = nameOn(other.accession);
        if (mine && theirs) return mine === theirs ? [] : [other];
        if (other.known && !(substitution(reading.hitId) && substitution(other.hitId))) return [{ ...other, known: false }];
        return [other];
    });
}

function nameReadingNote(reading) {
    if (!reading || !reading.accession) return null;
    const bare = accession => String(accession || '').replace(/\.\d+$/, '');
    const onSelect = !reading.select || bare(reading.accession) === bare(reading.select);
    const rejected = reading.rejected || [];
    const alternatives = (reading.alternatives || []).filter(other => bare(other.accession) !== bare(reading.accession));
    if (onSelect && !alternatives.length && !rejected.length) return null;
    let text = `${reading.typed} is read on ${reading.accession}, ${reading.basis}`;
    if (rejected.length) {
        // Tried where it did not fit: nothing else to offer.
        text += `: it is not a change on ${rejected
            .map(r => `${r.accession}, ${r.basis} (${r.actual} there, not ${r.stated})`).join(', nor on ')}.`;
        return { text, links: [] };
    }
    // (RefSeq's own pick stands in where a gene has no MANE Select, and
    // ClinVar's naming transcript where nobody said in time which it is;
    // neither is called MANE Select.)
    const select = reading.selectLabel === undefined ? 'MANE Select' : reading.selectLabel;
    const transcriptOf = other => (other.kind === 'select'
        ? (select ? `the ${select} transcript` : `the transcript ClinVar names ${reading.gene || 'the gene\'s'} variants on`)
        : other.kind === 'plus' ? 'the MANE Plus Clinical transcript' : 'another transcript');
    return {
        // No record decided the reading: say so when that is for want of asking.
        text: `${text}.${reading.searchFailed ? ' MyVariant could not be searched for the name, so no record decided this.' : ''}`,
        links: alternatives.map(other => ({
            variant: `${other.accession}:${reading.change}`,
            // ("which ClinVar lists" of a record that has a ClinVar entry, not of any record.)
            lead: other.known
                ? `Counted on ${transcriptOf(other)} the same name is another variant${other.inClinvar ? ', which ClinVar lists' : ''}:`
                : `If ${transcriptOf(other)} was meant, look up`
        }))
    };
}

// The coding substitution a query names ("c.512T>G"), when no transcript row
// shows the variant as that change; '' otherwise. Only for names counted on
// RefSeq transcripts — a gene symbol or an NM_/NR_ accession — because those
// are the rows listed, and only for substitutions, which have one spelling
// (an indel may legitimately come back re-spelled).
function codingSubstitutionNotShown(query, typedCdna, rows) {
    const subject = String(query || '').split(/[:\s]/)[0];
    if (!/^(?:N[MR]_\d+|[A-Za-z][A-Za-z0-9-]*)$/.test(subject.replace(/\.\d+$/, '')) || /^ENS|^LRG/i.test(subject)) return '';
    if (isGenomicVariant(query)) return '';
    const typed = normalizeCdnaForMatch(typedCdna);
    if (!/^c\.[*-]?\d+(?:[+-]\d+)?[acgt]>[acgt]$/.test(typed) || !(rows || []).length) return '';
    if (rows.some(row => normalizeCdnaForMatch(row.cDNA) === typed)) return '';
    const m = typed.match(/^(c\.[*-]?\d+(?:[+-]\d+)?)([acgt])>([acgt])$/);
    return `${m[1]}${m[2].toUpperCase()}>${m[3].toUpperCase()}`;
}

/*
 * ── Names ClinVar knows a variant by ────────────────────────────────────────
 *
 * "BRCA1 5382insC", "BRCA1 185delAG", "BRCA2 6174delT": what these variants
 * were called before HGVS, counted from a different first base, and still what
 * a clinic letter says. They are not HGVS and no service resolves them — the
 * first went to Ensembl as typed and failed, the second was read as a protein
 * change, "p.185delAG". The same goes for a protein-level frameshift
 * ("BRCA1 p.Gln1756ProfsTer74"), which Ensembl does not take as input.
 *
 * ClinVar lists them: each record carries the other names its variant goes
 * by. A name that will not resolve is looked up there, and when exactly one
 * variant of the gene goes by it, the lookup is run again for that variant's
 * HGVS name, saying that this is what was done.
 */

// One comparable spelling of a variant name: the sequence it is on and the
// "c."/"p." are dropped, and a protein change is put in single-letter codes
// with one way of writing a stop. "NP_009225.1:p.Gln1756ProfsTer74",
// "p.(Gln1756ProfsX74)" and "Q1756Pfs*74" all give "q1756pfs*74".
function variantNameKey(name) {
    let text = String(name || '').trim()
        .replace(/^[A-Za-z]{2}_\d+(?:\.\d+)?(?:\([^)]*\))?:/, '')
        .replace(/[()\s]/g, '')
        .replace(/^[cpgnm]\./i, '');
    if (/^[A-Za-z]{1,3}\d/.test(text)) {
        // "X" for a stop first, so the three-letter converter recognises it;
        // then one mark for a stop whichever codes the name was in.
        const stop = text.replace(/fsX(?=\d|\?|$)/i, 'fsTer').replace(/(\d)X$/i, '$1Ter');
        text = (convertProteinBodyToSingle(stop) || stop)
            .replace(/fs(?:Ter|Stop)(?=\d|\?|$)/i, 'fs*')
            .replace(/(\d)(?:Ter|Stop)$/i, '$1*');
    }
    return text.toLowerCase();
}

// Every comparable spelling of a name. ClinVar also lists names OMIM-style —
// "MTHFR, 677C-T, ALA222VAL (rs1801133)" — where each part is a name, and the
// old way of writing a nucleotide substitution has three forms that are one:
// "C677T", "677C>T", "677C-T".
function variantNameKeys(name) {
    const keys = new Set();
    for (const part of String(name || '').split(/,\s+/)) {
        const text = part.replace(/\s*\(rs\d+[^)]*\)\s*$/i, '').trim();
        const key = variantNameKey(text);
        if (key) keys.add(key);
        const bare = text.replace(/^[cgn]\./i, '').replace(/\s/g, '');
        let m = bare.match(/^([ACGT])(\d+)([ACGT])$/i);
        if (m) keys.add(`${m[2]}${m[1]}>${m[3]}`.toLowerCase());
        m = bare.match(/^(\d+)([ACGT])(?:->|>|-)([ACGT])$/i);
        if (m) keys.add(`${m[1]}${m[2]}>${m[3]}`.toLowerCase());
    }
    return keys;
}

// What to ask ClinVar's search for, given a name: no "*" (its search reads it
// as a wildcard), and a single-letter frameshift written out, which is the
// form ClinVar indexes ("Gln1756ProfsTer74" finds one record).
//
// The marks a name is written with stay. ClinVar matches "621+1G>T" as it
// stands (2 records) and has never seen "6211GT": stripped to letters and
// digits, as this used to do, the name was dropped from the search and the
// answer was CFTR's first 25 records of 9,631 — on the strength of which the
// page said ClinVar listed no CFTR variant under that name.
function clinvarSearchTextForName(name) {
    const text = String(name || '').trim()
        .replace(/^[A-Za-z]{2}_\d+(?:\.\d+)?(?:\([^)]*\))?:/, '')
        .replace(/[()\s]/g, '')
        .replace(/^[cpgnm]\./i, '');
    // (Single-letter codes are taken in either case: "q1756pfs*74" is the same name.)
    const three = aa => aaSingleToThree(aa);
    const residues = list => list.every(aa => three(aa) && aa !== '*');
    const fs = text.match(/^([A-Za-z])(\d+)([A-Za-z])?fs(?:\*|X|Ter)?(\d+)?$/i);
    if (fs && residues([fs[1]].concat(fs[3] ? [fs[3]] : []))) {
        return `${three(fs[1])}${fs[2]}${fs[3] ? three(fs[3]) : ''}fs${fs[4] ? `Ter${fs[4]}` : ''}`;
    }
    // Likewise a deletion, duplication or insertion over a range of residues:
    // ClinVar's records carry it in three-letter codes ("Glu746_Ala750del", 3
    // records) and it has never seen "E746_A750del".
    const indel = text.match(/^([A-Za-z])(\d+)_([A-Za-z])(\d+)(delins|del|dup|ins)([A-Za-z]*)$/i);
    if (indel && residues([indel[1], indel[3], ...indel[6]])) {
        return `${three(indel[1])}${indel[2]}_${three(indel[3])}${indel[4]}${indel[5].toLowerCase()}`
            + [...indel[6]].map(aa => three(aa)).join('');
    }
    // And a stop. With the "*" merely removed, "KRAS G12*" was searched as "G12",
    // which finds other things; a record of the stop is titled "(p.Gly12Ter)".
    const stop = text.match(/^([A-Za-z]{3}|[A-Za-z])(\d+)(?:\*|X|Ter)$/i);
    if (stop) {
        const ref = stop[1].length === 3 ? aaSingleToThree(aaThreeToSingle(stop[1]) || '') : three(stop[1]);
        if (ref && ref !== 'Ter') return `${ref}${stop[2]}Ter`;
    }
    return text.replace(/[^A-Za-z0-9+\->_]/g, '');
}

// "NM_007294.4(BRCA1):c.5266dup (p.Gln1756fs)" → { accession, gene, change }.
function parseClinvarTitle(title) {
    const m = String(title || '').match(/^([A-Za-z]{2}_\d+\.\d+)\(([A-Za-z0-9-]+)\):([cn]\.\S+)/);
    return m ? { accession: m[1], gene: m[2].toUpperCase(), change: m[3] } : null;
}

// Which of ClinVar's records (as /api/clinvar-protein returns them) is the
// variant of `gene` that goes by `name`: { id, title, hgvs }, or null when no
// record lists the name or more than one does. Records made of several
// variants (haplotypes) and records of another gene do not count.
function clinvarVariantNamed(variants, gene, name) {
    const matches = clinvarVariantsNamed(variants, gene, name);
    if (matches.length !== 1) return null;
    const titled = parseClinvarTitle(matches[0].title);
    return { id: String(matches[0].id), title: matches[0].title, hgvs: `${titled.accession}:${titled.change}` };
}

// Every single-variant record of `gene` among `variants` that goes by `name`.
function clinvarVariantsNamed(variants, gene, name) {
    const wanted = variantNameKeys(name);
    if (!wanted.size) return [];
    return (variants || []).filter((variant) => {
        if (variant?.variationCount !== 1) return false;
        const titled = parseClinvarTitle(variant.title);
        if (!titled || titled.gene !== String(gene).toUpperCase()) return false;
        return [].concat(variant.aliases || []).some(alias => Array.from(variantNameKeys(alias)).some(key => wanted.has(key)));
    });
}

// Every single-variant record of `gene` whose own title gives `name` as its
// protein change: "NM_005228.5(EGFR):c.2235_2249del (p.Glu746_Ala750del)".
// That is a description several variants can share, not a name for one.
function clinvarVariantsDescribed(variants, gene, name) {
    const wanted = variantNameKeys(name);
    if (!wanted.size) return [];
    return (variants || []).filter((variant) => {
        if (variant?.variationCount !== 1) return false;
        const titled = parseClinvarTitle(variant.title);
        if (!titled || titled.gene !== String(gene).toUpperCase()) return false;
        const protein = (String(variant.title).match(/\((p\.[^()]+)\)\s*$/) || [])[1];
        return Boolean(protein) && wanted.has(variantNameKey(protein));
    });
}

// How many records an other-name search asks for. ClinVar returns the newest
// first, so the variant a long-standing name belongs to comes LAST: of the 96
// records for "CFTR F508del", c.1521_1523del (Variation 7105) is the 96th.
const CLINVAR_NAME_SEARCH_SIZE = 200;

/*
 * The variant of `gene` ClinVar knows as `name`: { id, title, hgvs, basis }.
 * null when it knows none, or more than one; undefined when that cannot be
 * told. Never throws.
 *
 *   basis 'name'     exactly one record lists `name` among its other names
 *                    ("F508del" for c.1521_1523del — though a second variant,
 *                    c.1522_1524del, has the same protein change: the name is
 *                    the first one's);
 *   basis 'protein'  no record lists it as a name, and exactly one has it as
 *                    the protein change in its title.
 *
 * "Knows none" is a statement about ClinVar and is made only on its word:
 *   - ClinVar says it has never seen the text (esearch's phrasesnotfound,
 *     passed on by the proxy as `notFound`). Asked that way it answers for
 *     the gene alone — 85,659 records for "BRCA1 9999delT" — which says
 *     nothing about the name; or
 *   - everything the search found is in hand, with each record's names, and
 *     none of it is this.
 * A list cut short in which the name was not found, and an answer without the
 * names (a backend deployed before it sent them), settle nothing.
 *
 * `told`, when given, receives how it went: { outcome, matches, returned,
 * total, candidates }, outcome being 'found' | 'none' | 'several' (records
 * that list the name) | 'described' (records with that protein change) |
 * 'partial' | 'no-names' | 'failed'; `candidates` are the several, as
 * { id, title, hgvs }.
 */
async function resolveClinvarOtherName(gene, name, fetchVariants = fetchClinvarProteinVariants, told = {}) {
    const text = clinvarSearchTextForName(name);
    if (!gene || !text) { told.outcome = 'none'; return null; }
    try {
        const { variants = [], total, notFound = [] } = await fetchVariants(gene, [text], CLINVAR_NAME_SEARCH_SIZE);
        told.returned = variants.length;
        told.total = Number.isFinite(Number(total)) ? Number(total) : variants.length;
        if ([].concat(notFound || []).some(phrase => String(phrase).toLowerCase() === text.toLowerCase())) {
            told.outcome = 'none';
            return null;
        }
        const named = clinvarVariantsNamed(variants, gene, name);
        told.matches = named.length;
        if (named.length === 1) {
            told.outcome = 'found';
            return { ...clinvarVariantNamed(named, gene, name), basis: 'name' };
        }
        const listed = records => records.map((variant) => {
            const titled = parseClinvarTitle(variant.title);
            return { id: String(variant.id), title: variant.title, hgvs: `${titled.accession}:${titled.change}` };
        });
        if (named.length > 1) { told.outcome = 'several'; told.candidates = listed(named); return null; }
        // Not among the names in hand. Is that all there is?
        if (variants.length && !variants.some(v => Array.isArray(v?.aliases))) { told.outcome = 'no-names'; return undefined; }
        if (told.total > variants.length) { told.outcome = 'partial'; return undefined; }
        const described = clinvarVariantsDescribed(variants, gene, name);
        told.matches = described.length;
        if (described.length === 1) {
            told.outcome = 'found';
            const titled = parseClinvarTitle(described[0].title);
            return { id: String(described[0].id), title: described[0].title, hgvs: `${titled.accession}:${titled.change}`, basis: 'protein' };
        }
        told.outcome = described.length ? 'described' : 'none';
        told.candidates = listed(described);
        return null;
    } catch (err) {
        console.warn('ClinVar other-name lookup failed', err);
        told.outcome = 'failed';
        return undefined;
    }
}

// What the progress panel says about an other-name lookup that found no
// single variant, from what resolveClinvarOtherName told.
function otherNameOutcomeText(told, gene, name) {
    switch (told && told.outcome) {
    case 'several': return `${told.matches} ${gene} variants are listed under "${name}" — not for this page to choose between`;
    case 'described': return `not a name ClinVar lists; ${told.matches} ${gene} variants have this protein change — it does not say which`;
    case 'partial': return `ClinVar returned ${told.returned} of ${told.total} records for "${name}" and none of those goes by it — not settled`;
    case 'no-names': return 'this backend does not pass on ClinVar\'s other names — could not be consulted';
    case 'failed': return 'could not be consulted';
    default: return `no ${gene} variant listed under "${name}"`;
    }
}

// How a lookup run for the variant ClinVar knows a name by says so.
function otherNameNote(renamed, long = false) {
    if (renamed.basis === 'protein') {
        return `"${renamed.name}" is the protein change of one variant in ClinVar, ${renamed.title} (Variation ${renamed.id})`
            + (long ? ', which is what is shown here.' : '');
    }
    return long
        ? `"${renamed.name}" is another name ClinVar lists for ${renamed.title} (Variation ${renamed.id}), which is what is shown here.`
        : `"${renamed.name}" is another name for ${renamed.title} (Variation ${renamed.id})`;
}

// "BRCA1:c.5266dup" → { gene: 'BRCA1', change: 'c.5266dup' }: a coding change
// named on a gene symbol, which does not say which transcript it is counted
// on. Null for anything that does (an accession) or is not a c. change.
function geneSymbolCodingName(query) {
    const m = String(query || '').trim().match(/^([A-Za-z][A-Za-z0-9-]{0,19})\s*[:\s]\s*(c\.\S+)$/);
    if (!m) return null;
    const gene = m[1].toUpperCase();
    // (RefSeq and LRG accessions carry an underscore and never get this far.)
    if (/^ENS[GPT]\d/.test(gene) || isChromosomeLikeGeneSymbol(gene)) return null;
    return { gene, change: m[2] };
}

// (Ensembl's archive names the transcripts of its day: the gene's MANE Select
// transcript is there in another version, if at all — NM_000546.5 where MANE
// Select is NM_000546.6. Such a row is not MANE Select and is not labelled so,
// but it is that transcript: `maneSelectVersion` holds the accession it is a
// version of, and it is the row shown. See fetchVepHgvsHg19.)
function markManeTranscripts(transcripts, accessions) {
    const unversioned = accession => String(accession || '').toUpperCase().replace(/\.\d+$/, '');
    return transcripts.map((t) => {
        const maneSelect = Boolean(t.maneSelect || accessions.some(a => sameTranscript(a, t.transcript)));
        const versionOf = !maneSelect && t.archive
            ? accessions.find(a => unversioned(a) === unversioned(t.transcript)) : '';
        return { ...t, maneSelect, ...(versionOf ? { maneSelectVersion: versionOf } : {}) };
    });
}

// What the card says beside a transcript that Ensembl's archive named.
function ensemblArchiveNote(row) {
    return 'Named by Ensembl\'s GRCh37 archive (release 99, 2020): the current Ensembl service did not answer. '
        + (row && row.maneSelectVersion
            ? `${row.transcript} is another version of the MANE Select transcript, ${row.maneSelectVersion}: where the two versions differ, so does the numbering.`
            : 'Its transcripts are in the versions of that release, which can be numbered differently from today\'s, and it does not say which is MANE Select.');
}

function selectCanonicalTranscript(candidates, targetProtein) {
    if (!candidates?.length) return 0;
    const rank = t => {
        const nm = String(t.transcript || '').match(/^NM_0*(\d+)/i);
        const proteinMatch = targetProtein && sameProteinChange(
            parseProteinChange(t.protein), parseProteinChange(targetProtein));
        // When MANE is unavailable keep the established RefSeq accession
        // preference, including UTRs; a longer CDS is not a clinical default.
        // (Of several versions of the MANE Select transcript — Ensembl's archive
        // has NM_004985.3 and .4 where MANE Select is .5 — the latest.)
        const version = Number((String(t.transcript || '').match(/\.(\d+)$/) || [])[1]) || 0;
        return [proteinMatch ? 1 : 0, t.maneSelect ? 1 : 0, t.maneSelectVersion ? 1 + version : 0,
            nm ? 1 : 0, nm ? -Number(nm[1]) : 0, t.canonicalSource ? 1 : 0,
            ({ vep: 4, snpeff: 3, recoder: 2, root: 1 })[t.source] || 0,
            t.protein ? 1 : 0];
    };
    let best = 0;
    candidates.forEach((t, i) => {
        const a = rank(t), b = rank(candidates[best]);
        const difference = a.map((v, j) => v - b[j]).find(v => v !== 0);
        if (difference > 0) best = i;
    });
    return best;
}

function selectTranscriptForQuery(candidates, query = '') {
    if (!candidates.length) return 0;
    const intent = parseMyVariantQueryIntent(query);
    const accession = /^(?:NM_|NR_|ENST|LRG_)/i.test(intent.gene) ? intent.gene : '';
    // Multiple transcripts can have the same c. change. Honour an explicit
    // accession; otherwise prefer MANE/canonical among those exact matches.
    //
    // The accession is matched with its version first, then without: the rows
    // are GRCh37 annotation and can be a version behind the one asked for. A
    // name read on NM_000267.4 (NF1's MANE Plus Clinical transcript) has its
    // row under NM_000267.3 — the same change on the same transcript — and
    // used to be shown instead on MANE Select, under another c. name than the
    // one typed.
    for (const wanted of [accession, accession.replace(/\.\d+$/, '')]) {
        const matches = candidates.map((t, i) => ({ ...t, originalIndex: i }))
            .filter(t => (!wanted || sameTranscript(wanted, t.transcript))
                && intent.cdnaTarget && t.cDNA.toLowerCase() === intent.cdnaTarget);
        if (matches.length) return matches[selectCanonicalTranscript(matches)].originalIndex;
    }
    const protein = intent.proteinTarget?.triple || intent.proteinTarget?.single;
    return selectCanonicalTranscript(candidates, protein);
}

function buildTranscriptDisplay(candidates, query = '') {
    const unique = Array.from(new Map(candidates.map(t => {
        const safe = { ...t, protein: isNoncodingCdna(t.cDNA) ? '' : (t.protein || '') };
        return [`${safe.transcript}|${safe.cDNA}|${safe.protein}`, safe];
    })).values());
    const index = selectTranscriptForQuery(unique, query);
    const transcriptsList = unique.map((t, i) => ({ ...t, canonical: i === index }));
    const selected = transcriptsList[index] || null;
    return {
        transcriptsList, selected,
        // Downstream searches consume only the selected transcript's notation.
        cDNAHTML: selected?.cDNA ? `<strong>${escapeHtml(selected.cDNA)}</strong>` : '',
        canonicalProtein: selected?.protein || ''
    };
}

function buildCanonicalFromAnnotation(annotation, targetProtein, query = '') {
    const candidates = [];
    for (const ann of [].concat(annotation?.snpeff?.ann || [])) {
        // snpEff also reports protein-structure contacts, one row per PDB pair
        // ("4QO1:B_169-B_213:NM_001126114.2", structural_interaction_variant) —
        // 762 of them for TP53 R213*, each of which was listed as a transcript.
        if (ann?.feature_type === 'interaction') continue;
        if (ann?.hgvs_c) candidates.push({
            transcript: ann.feature_id || '', cDNA: ann.hgvs_c,
            protein: ann.hgvs_p || '', effect: ann.effect || '',
            gene: ann.genename || ann.gene_name || '', source: 'snpeff'
        });
    }
    // A bare c. from ClinVar's or dbNSFP's list says nothing about protein or
    // effect, so it must not stand in for a row that does. ClinVar lists the
    // current transcript version (NM_000546.6) beside snpEff's older one (.5);
    // the bare row, being the MANE version, was the one selected, and TP53 R175H
    // was shown with "p.: N/A, Effect: N/A" whenever Ensembl had not answered.
    // (Compared without the version, and with "c.5266dupC" read as "c.5266dup".)
    const rowKey = (transcript, change) => `${String(transcript || '').replace(/\.\d+$/, '').toUpperCase()}|${normalizeCdnaForMatch(change) || change}`;
    const described = new Set(candidates.map(c => rowKey(c.transcript, c.cDNA)));
    for (const value of [].concat(annotation?.hgvsc || [], annotation?.clinvar?.hgvs?.coding || [], annotation?.dbnsfp?.hgvsc || [])) {
        const { transcript, change } = splitTranscriptHgvs(value);
        if (change && !described.has(rowKey(transcript, change))) {
            candidates.push({ transcript, cDNA: change, protein: '', source: 'root' });
        }
    }
    return buildTranscriptDisplay(candidates, query || (targetProtein ? `GENE:p.${targetProtein}` : ''));
}

// Convert hgvsg notation (e.g. "NC_000001.11:g.230710048A>C" or "NC_000001.11:g.230710047_230710048delinsGA")
// to MyVariant.info notation ("chr1:g.230710048A>C" etc.).
function convertHgvsgToMyVariant(hgvsg) {
    // Split accession and variant part. The mitochondrial genome is written
    // "m." rather than "g." (NC_012920.1:m.8993T>G); splitting on ":g." alone
    // turned every mitochondrial answer into "chrMT:g.undefined", which was
    // then looked up, and handed to VEP, as if it were a variant.
    const m = String(hgvsg).match(/^([^:]+):[gm]\.(.+)$/);
    if (!m) throw new Error(`Cannot read genomic HGVS ${hgvsg}`);
    const chr = accessionToChr(m[1]);
    if (!chr) throw new Error(`Cannot map accession ${m[1]} to chromosome`);
    return `chr${chr}:g.${m[2]}`;
}

// Convert SPDI notation (e.g. "NC_000001.11:230710047:A:C") to MyVariant.info notation.
function convertSpdiToMyVariant(spdi) {
    // Format: accession:position:ref:alt, 0-based coordinate
    const parts = spdi.split(':');
    if (parts.length !== 4) throw new Error(`Invalid SPDI: ${spdi}`);
    const [accession, posStr, ref, alt] = parts;
    const chr = accessionToChr(accession);
    if (!chr) throw new Error(`Cannot map accession ${accession} to chromosome`);
    const pos0 = parseInt(posStr, 10);
    // An SPDI position is a 0‑based INTERBASE coordinate: "skip this many bases,
    // then apply the change". So the first base the change touches is 1‑based
    // pos0 + 1 — and when nothing is deleted, the change sits in the gap between
    // 1‑based bases pos0 and pos0 + 1.
    const start = pos0 + 1;
    // The SPDI format expresses simple substitutions, insertions and deletions. See:
    // https://www.ncbi.nlm.nih.gov/variation/notation/ for specification.
    // When the reference (ref) string is non‑empty and the alternate (alt) string is non‑empty, this is a substitution/multi‑nucleotide change.
    // When the ref is non‑empty and alt is empty, this is a deletion. The deleted region spans ref.length bases starting at the 0‑based position.
    // When ref is empty and alt is non‑empty, this is an insertion into the gap described above.
    // Construct MyVariant.info HGVS strings accordingly:
    if (ref && alt) {
        // Substitution or multi‑nucleotide change: chrN:g.startREF>ALT
        const start1 = start;
        return `chr${chr}:g.${start1}${ref}>${alt}`;
    }
    if (ref && !alt) {
        // Deletion: deletion of ref.length bases starting at start
        const end = start + ref.length - 1;
        // If a single base is deleted, use g.posdel; for multi‑base deletion use g.start_enddel
        if (ref.length === 1) {
            return `chr${chr}:g.${start}${ref}>-`;
        }
        return `chr${chr}:g.${start}_${end}del`;
    }
    if (!ref && alt) {
        // Insertion. HGVS names the two bases FLANKING the gap, which are 1‑based
        // pos0 and pos0 + 1 — i.e. `start - 1` and `start`, not `start` and
        // `start + 1`. Naming the latter placed every SPDI insertion one base too
        // far 3′, which is a DIFFERENT ALLELE whenever the inserted bases are not
        // a repeat of the base that was hopped over: Ensembl answers
        // "chr13:g.32906698_32906699insCA" with SPDI NC_000013.10:32906698::CA,
        // and reading that back as g.32906699_32906700insCA made the lookup
        // adopt — and annotate — the neighbouring ClinVar variant 2505518.
        return `chr${chr}:g.${pos0}_${pos0 + 1}ins${alt}`;
    }
    // Both ref and alt empty describes no change at all — refuse rather than
    // emit malformed HGVS ("g.123>") that downstream parsers would choke on.
    throw new Error(`SPDI describes no sequence change: ${spdi}`);
}

// The GRCh37 mirror is preferred: complex clinical variants are catalogued
// relative to hg19/GRCh37, and its hgvsg/spdi come back in GRCh37 directly.
// The main host is a degraded-mode fallback for when the mirror is down (it
// 500s in bursts) — its coordinates are GRCh38, which the candidate conversion
// detects from the NC_ accession version and lifts back to hg19.
const RECODER_HOSTS = ['https://grch37.rest.ensembl.org', 'https://rest.ensembl.org'];

// Which of those hosts may answer this query.
//
// A chromosomal coordinate means nothing without its assembly, and every
// genomic query that reaches the recoder is GRCh37 (GRCh38 input was lifted up
// front). The main host reads the very same numbers as GRCh38 — another locus —
// and answers without complaint: asked for chr9:g.21971058del it returns SPDI
// NC_000009.12:21971057:C:, which the candidate conversion then "lifts back" to
// chr9:g.21971057C>-, one base away, the deletion of a different base. So a
// genomic query fails over to nobody: with the mirror down the lookup reports
// an outage instead of answering about somewhere else.
//
// A transcript-level query carries no coordinate and fails over as before, and
// so does the mitochondrion, whose sequence is the same in both assemblies.
//
// Not a name on one of Ensembl's own transcripts or proteins, though. Those
// have another version on each assembly, and the host reads the name on the
// one it has, whatever version the name gives: "ENST00000288602.6:c.1799T>A"
// — BRAF V600E on GRCh37's version 6 — is read by the main host on its version
// 12, where that position is another base, and refused ("names a reference
// base that is not there"); where the base happened to agree it would be
// another variant. Such a name is not sent there. (VEP's reading of a
// transcript's name on Ensembl's GRCh37 archive, which has the same versions,
// is what is left: fetchVepHgvsHg19.)
function recoderHostsFor(query) {
    const parts = splitGenomicHgvsPositions(query);
    if (parts && !/^MT?$/.test(parts.chrom)) return RECODER_HOSTS.slice(0, 1);
    return /^ENS[TP]\d+(?:\.\d+)?:/i.test(String(query || '').trim()) ? RECODER_HOSTS.slice(0, 1) : RECODER_HOSTS;
}

// "ENST00000288602.6:c.1799T>A": a change named on one of Ensembl's transcripts.
function namesEnsemblTranscript(query) {
    return /^ENST\d+(?:\.\d+)?:[cn]\./i.test(String(query || '').trim());
}

async function fetchVariantRecoderEnsembl(query, { abandoned = null } = {}) {
    // Ensembl names the mitochondrial chromosome MT ("MT:g.8993T>G") and cannot
    // parse MyVariant's "chrMT:g.…" — the one spelling the rest of this pipeline
    // uses, since it is the one MyVariant files records under.
    const encoded = encodeURIComponent(String(query).replace(/^chrMT:g\./i, 'MT:g.'));
    const attemptsPerHost = 2;
    const hosts = recoderHostsFor(query);
    let lastErr = null;
    for (let hostIdx = 0; hostIdx < hosts.length; hostIdx++) {
        const url = `${hosts[hostIdx]}/variant_recoder/human/${encoded}?content-type=application/json`;
        let response;
        try {
            response = await fetchWithRetry(url, {
                headers: {
                    'Accept': 'application/json'
                }
            }, API_TIMEOUT_MS.recoder, {
                attempts: attemptsPerHost,
                shouldStop: abandoned,
                onAttempt: ({ attempt }) => LookupProgress.attempt(
                    'recoder', hostIdx * attemptsPerHost + attempt, hosts.length * attemptsPerHost)
            });
        } catch (err) {
            // Transport-level failure after this host's retries — try the next host,
            // unless the answer is no longer wanted.
            lastErr = err;
            if (err && err.retryable && hostIdx < hosts.length - 1 && !(abandoned && abandoned())) continue;
            throw err;
        }
        if (!response.ok) {
            const text = await response.text();
            const err = new Error(`Variant recoder request failed (${response.status}): ${text}`);
            err.status = response.status;
            // A 4xx here means Ensembl parsed the request and rejected the variant —
            // a real answer, no point asking another host. A 5xx means the service
            // is unwell and the variant may be perfectly fine, so fail over.
            err.retryable = RETRYABLE_HTTP_STATUS.has(response.status);
            lastErr = err;
            if (err.retryable && hostIdx < hosts.length - 1) continue;
            throw err;
        }
        return response.json();
    }
    throw lastErr || new Error('Variant recoder request failed');
}

const NCBI_VARIATION_SERVICES_BASE = 'https://api.ncbi.nlm.nih.gov/variation/v0';

// NCBI's contextual SPDIs are VCF-style anchored alleles (a deletion arrives
// as "TAAT→T", a duplication as "G→GG") — convertSpdiToMyVariant() would turn
// those into non-minimal HGVS that MyVariant does not index. Trim the shared
// bases to the minimal event. Trim order changes which flank survives in a
// repeat region: prefix-first leaves the 3'-most placement (the HGVS one),
// suffix-first the 5'-most (the left-aligned VCF one). MyVariant files the same
// indel under either depending on which source contributed the record, so
// return BOTH minimal forms — they collapse to one for substitutions, and the
// existing candidate selection keeps whichever one actually resolves.
// Input: a contextual SPDI object; output: minimal SPDI strings (0-2 entries,
// empty when deleted and inserted sequences are identical, i.e. no variant).
function minimalSpdiForms(s) {
    const seqId = String(s.seq_id || '');
    const del0 = String(s.deleted_sequence || '');
    const ins0 = String(s.inserted_sequence || '');
    const pos0 = s.position;
    const forms = [];
    for (const prefixFirst of [true, false]) {
        let d = del0;
        let i = ins0;
        let p = pos0;
        const trimPrefix = () => {
            while (d.length && i.length && d[0] === i[0]) { d = d.slice(1); i = i.slice(1); p += 1; }
        };
        const trimSuffix = () => {
            while (d.length && i.length && d[d.length - 1] === i[i.length - 1]) { d = d.slice(0, -1); i = i.slice(0, -1); }
        };
        if (prefixFirst) { trimPrefix(); trimSuffix(); } else { trimSuffix(); trimPrefix(); }
        if (d || i) forms.push(`${seqId}:${p}:${d}:${i}`);
    }
    return Array.from(new Set(forms));
}

// Last-resort nomenclature resolver: NCBI Variation Services (SPDI services).
// Independent infrastructure from Ensembl — it has stayed up through the
// outages that take both recoder hosts down — and CORS-open (verified live).
//
// Scope is deliberately narrow: accessioned nucleotide HGVS (NM_/NC_/NG_/NR_
// with c./g./n.). Gene-symbol and protein queries need Ensembl's resolver, and
// chr-form genomic input never needs the recoder to resolve. The result is a
// minimal recoder-SHAPED array carrying GRCh37 SPDI candidates only — no
// transcript nomenclature — so the existing candidate-conversion path consumes
// it unchanged. Returns null (never throws to the caller's benefit) when the
// query is out of scope or NCBI has no answer.
async function fetchVariationServicesRecoder(query) {
    const q = String(query || '').trim();
    if (!/^N[CMGR]_\d+/i.test(q) || !/:[gcn]\./i.test(q)) return null;
    const headers = { 'Accept': 'application/json' };
    const ctxRes = await fetchWithTimeout(
        `${NCBI_VARIATION_SERVICES_BASE}/hgvs/${encodeURIComponent(q)}/contextuals`,
        { headers }, API_TIMEOUT_MS.variationServices);
    if (!ctxRes.ok) return null;
    const ctx = await ctxRes.json();
    const contextual = ((ctx && ctx.data && ctx.data.spdis) || [])
        .find((s) => s && s.seq_id && Number.isInteger(s.position));
    if (!contextual) return null;
    const spdiStr = (s) => `${s.seq_id}:${s.position}:${s.deleted_sequence || ''}:${s.inserted_sequence || ''}`;
    let genomic;
    if (/^NC_/i.test(contextual.seq_id)) {
        // Already chromosome-placed — no remap round-trip needed.
        genomic = [contextual];
    } else {
        const eqRes = await fetchWithTimeout(
            `${NCBI_VARIATION_SERVICES_BASE}/spdi/${encodeURIComponent(spdiStr(contextual))}/all_equivalent_contextual`,
            { headers }, API_TIMEOUT_MS.variationServices);
        if (!eqRes.ok) return null;
        const eq = await eqRes.json();
        genomic = ((eq && eq.data && eq.data.spdis) || [])
            .filter((s) => s && /^NC_/i.test(String(s.seq_id)) && Number.isInteger(s.position));
    }
    // Prefer GRCh37 placements (consumed as-is); fall back to GRCh38 ones,
    // which the candidate conversion lifts by accession version.
    const grch37 = genomic.filter((s) => assemblyFromNcAccession(String(s.seq_id)) === 'GRCh37');
    const chosen = grch37.length ? grch37 : genomic;
    const spdiCandidates = chosen.flatMap(minimalSpdiForms);
    if (!spdiCandidates.length) return null;
    const data = [{ [q]: { spdi: spdiCandidates } }];
    // Non-index array property: invisible to JSON.stringify and the per-allele
    // consumers, but lets the progress panel say where the answer came from.
    data.__vsFallback = true;
    return data;
}

// Ensembl recoder with NCBI Variation Services as a final fallback. The
// original Ensembl error is preserved when NCBI cannot help either, so outage
// reporting keeps naming the service that actually failed.
//
// NCBI used to be asked only once Ensembl had failed outright — after four
// attempts of 12 s each. For NM_007294.4:c.68_69del (BRCA1 185delAG) that was
// 53 s of waiting for an answer NCBI gives in one. Ensembl still goes first
// and is preferred (its answer carries transcript rows), but if it has not
// answered after a short head start NCBI is asked alongside it, and the first
// usable answer is taken. A name outside NCBI's scope waits for Ensembl as before.
async function fetchVariantRecoder(query) {
    let ensemblErr = null;
    // Once NCBI's answer has been taken, Ensembl's remaining retries are called
    // off: nothing reads their answer, and the service is slow as it is.
    let answerTaken = false;
    const ensembl = fetchVariantRecoderEnsembl(query, { abandoned: () => answerTaken })
        .catch((err) => { ensemblErr = err; return null; });
    const pending = Symbol('pending');
    const early = await Promise.race([
        ensembl,
        new Promise(resolve => setTimeout(() => resolve(pending), API_TIMEOUT_MS.recoderHeadStart))
    ]);
    if (early && early !== pending) return early;
    const ncbi = fetchVariationServicesRecoder(query).catch((vsErr) => {
        console.warn('NCBI Variation Services fallback failed:', vsErr);
        return null;
    });
    const answer = early === pending
        // Ensembl is still working: whichever of the two has an answer first.
        ? await new Promise((resolve) => {
            let left = 2;
            for (const source of [ensembl, ncbi]) {
                source.then((value) => {
                    left -= 1;
                    if (value || left === 0) resolve(value || null);
                });
            }
        })
        // Ensembl has already failed.
        : await ncbi;
    if (answer) {
        answerTaken = true;
        return answer;
    }
    // Both done without an answer (the promise above resolves null only then).
    await ensembl;
    throw ensemblErr || new Error('Variant recoder request failed');
}

// Ensembl REST hosts that serve the /map assembly-conversion endpoint. The
// GRCh37 mirror is a separate deployment answering the same paths in both
// directions, and it has stayed up through outages that took the main host's
// /map and /vep endpoints down entirely — so it is worth trying before giving up.
const ENSEMBL_MAP_HOSTS = ['https://rest.ensembl.org', 'https://grch37.rest.ensembl.org', ENSEMBL_GRCH37_ARCHIVE];

// Liftover a genomic variant from hg38 to hg19 using Ensembl REST API. If the
// conversion fails or the variant is already hg19, returns the original
// variant. Expects variant in form 'chr7:g.140753336A>T'.
//
// Returning the input unchanged on failure means callers proceed with an hg38
// coordinate labelled hg19, so an outage on one host quietly degrades lookup
// accuracy rather than erroring — hence the failover across hosts.
async function liftoverHg38ToHg19(variant) {
    const m = variant.match(/^chr([\w]+):g\.(\d+)([A-Za-z-]+)>([A-Za-z-]+)/);
    if (!m) return variant;
    const chrom = m[1];
    const pos = parseInt(m[2], 10);
    const ref = m[3];
    const alt = m[4];
    // Build URL for liftover using Ensembl map endpoint
    const path = `/map/human/GRCh38/${chrom}:${pos}..${pos}:1/GRCh37?content-type=application/json`;
    for (const host of ENSEMBL_MAP_HOSTS) {
        try {
            const res = await fetchWithTimeout(`${host}${path}`, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.liftover);
            if (!res.ok) continue; // transient or host-specific — try the next host
            const data = await res.json();
            const mappings = (data && data.mappings) || [];
            // Only accept a mapping that landed on the same chromosome in GRCh37;
            // a segment can map to a patch or scaffold, and taking mappings[0]
            // blind turns that into a confident wrong coordinate.
            const mapped = mappings
                .map((entry) => entry && entry.mapped)
                .find((mp) => mp
                    && String(mp.assembly || '').toUpperCase() === 'GRCH37'
                    && String(mp.seq_region_name || '').replace(/^chr/i, '') === String(chrom).replace(/^chr/i, '')
                    && Number.isInteger(mp.start) && mp.start > 0);
            if (mapped) return `chr${chrom}:g.${mapped.start}${ref}>${alt}`;
            // The host answered cleanly with nothing to offer; another host will
            // not know better.
            return variant;
        } catch (err) {
            // Network error or timeout — fall through to the next host.
        }
    }
    return variant;
}

// Split a chr-form genomic HGVS string into its coordinate parts so the
// positions can be remapped between assemblies without understanding the
// event: { chrom, start, end (null for single-position forms), rest } —
// "chr7:g.140453136A>T" → { chrom:'7', start:140453136, end:null, rest:'A>T' },
// "chr16:g.2122948_2122950del" → { chrom:'16', start:2122948, end:2122950, rest:'del' }.
// Returns null for anything that is not chrN:g.<pos>[_<pos>]…
function splitGenomicHgvsPositions(gv) {
    const m = String(gv || '').match(/^(?:chr)?([0-9]{1,2}|[XY]|MT?):g\.(\d+)(?:_(\d+))?(.*)$/i);
    if (!m) return null;
    return {
        chrom: m[1].toUpperCase(),
        start: parseInt(m[2], 10),
        end: m[3] ? parseInt(m[3], 10) : null,
        rest: m[4] || ''
    };
}

// Rewrite an NC_-accession genomic HGVS string ("NC_000007.14:g.140753336A>T")
// into the chr form the rest of the pipeline speaks ("chr7:g.140753336A>T").
// The accession VERSION is deliberately dropped — assemblyFromNcAccession()
// reads it separately, before this conversion discards it. Returns null when
// the accession is not a recognised human chromosome (leaves MT and scaffolds
// to the recoder, which understands them natively).
function ncGenomicToChr(gv) {
    const m = String(gv || '').match(/^NC_(\d{6})\.\d+:(g\..*)$/i);
    if (!m) return null;
    const num = parseInt(m[1], 10);
    if (!GRCH37_NC_VERSIONS[num]) return null;
    const chrom = num === 23 ? 'X' : num === 24 ? 'Y' : String(num);
    return `chr${chrom}:${m[2]}`;
}

// Strictly map a chr-form genomic HGVS string from GRCh38 to GRCh37.
//
// This is the explicit path behind the GRCh38 input toggle — the user DECLARED
// the coordinates GRCh38, so unlike liftoverHg38ToHg19() (a best-effort guess
// tried when a direct fetch 404s) every failure here throws: proceeding with
// an hg38 position labelled hg19 would confidently annotate the wrong locus.
// Refuses mappings that land on a different chromosome (patch/scaffold),
// change length, flip strand, or split into multiple segments.
async function mapGrch38GenomicToGrch37(gv) {
    const parts = splitGenomicHgvsPositions(gv);
    if (!parts) {
        throw new Error(`could not read a chromosome coordinate out of "${gv}"`);
    }
    const { chrom, start, end, rest } = parts;
    const spanEnd = end || start;
    const span = `${chrom}:${start}..${spanEnd}`;
    const path = `/map/human/GRCh38/${span}:1/GRCh37?content-type=application/json`;
    let lastErr = null;
    for (const host of ENSEMBL_MAP_HOSTS) {
        let data;
        try {
            const res = await fetchWithTimeout(`${host}${path}`, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.liftover);
            if (!res.ok) {
                lastErr = new Error(`Ensembl assembly map returned ${res.status}`);
                continue; // transient or host-specific — try the next host
            }
            data = await res.json();
        } catch (err) {
            lastErr = err;
            continue;
        }
        // The host answered: its verdict is final, another host will not know better.
        const mapped = ((data && data.mappings) || [])
            .map((entry) => entry && entry.mapped)
            .filter((mp) => mp && String(mp.assembly || '').toUpperCase() === 'GRCH37');
        if (!mapped.length) {
            throw new Error(`${span} (GRCh38) has no GRCh37 equivalent`);
        }
        if (mapped.length > 1) {
            throw new Error(`${span} (GRCh38) maps to multiple GRCh37 segments — no unambiguous equivalent`);
        }
        const mp = mapped[0];
        if (String(mp.seq_region_name || '').replace(/^chr/i, '').toUpperCase() !== chrom) {
            throw new Error(`${span} (GRCh38) maps to ${mp.seq_region_name} in GRCh37, not chromosome ${chrom}`);
        }
        if (mp.strand !== undefined && Number(mp.strand) === -1) {
            throw new Error(`${span} (GRCh38) maps to the opposite strand in GRCh37`);
        }
        if (!Number.isInteger(mp.start) || mp.start <= 0 || (mp.end - mp.start) !== (spanEnd - start)) {
            throw new Error(`${span} (GRCh38) does not map cleanly to GRCh37`);
        }
        return `chr${chrom}:g.${mp.start}${end ? `_${mp.end}` : ''}${rest}`;
    }
    throw lastErr || new Error('Ensembl assembly mapping service unavailable');
}



// Read a known GRCh38 start coordinate out of a myvariant.info annotation.
// dbNSFP and dbSNP both carry one for variants they index, which lets the gnomAD
// v4 proxy skip its Ensembl liftover — faster, and it keeps the card working when
// Ensembl's assembly-mapping API is down.
function extractHg38Start(annotation) {
    if (!annotation) return null;
    const candidates = [
        annotation.hg38 && annotation.hg38.start,
        annotation.dbnsfp && annotation.dbnsfp.hg38 && annotation.dbnsfp.hg38.start,
        annotation.dbsnp && annotation.dbsnp.hg38 && annotation.dbsnp.hg38.start,
    ];
    for (const value of candidates) {
        const n = Number.parseInt(value, 10);
        if (Number.isInteger(n) && n > 0) return n;
    }
    return null;
}

// When the GRCh38 input toggle lifted the user's own coordinate, both builds'
// positions are known before any annotation arrives. Remembered here (reset on
// every submit) so knownHg38Start() can hand the gnomAD v4 proxy the GRCh38
// start even for variants whose annotation lacks one — the user typed it.
let inputLiftoverGlobal = null; // { pos37, pos38 } | null

// GRCh38 start for the gnomAD v4 proxy: prefer the annotation's own hg38
// field, fall back to the toggle-lifted input when it is the same variant
// (matching GRCh37 start — a recoder fallback may have resolved elsewhere).
function knownHg38Start(annotation, pos37) {
    const fromAnnotation = extractHg38Start(annotation);
    if (fromAnnotation) return fromAnnotation;
    if (inputLiftoverGlobal && Number(pos37) === inputLiftoverGlobal.pos37) {
        return inputLiftoverGlobal.pos38;
    }
    return null;
}

// Fetch gnomAD v4.1 (GRCh38) data for a variant.
// Liftover GRCh37→GRCh38 is done server-side by the proxy; pass pos38 when the
// annotation already supplies the GRCh38 start so the proxy can skip it.
// Returns { status, data?, grch38Id?, message? } or null on hard failure.
async function fetchGnomadV4(chrom, pos37, ref, alt, pos38) {
    const c = String(chrom).replace(/^chr/i, '');
    if (!c || !pos37 || !ref || !alt) return null;
    // Mitochondrial variants live in a call set of their own, which the proxy
    // does not read (see fetchGnomadMitochondrial).
    if (isMitochondrialChromosome(c)) return fetchGnomadMitochondrial(pos37, ref, alt).catch(() => null);
    const endpoint = getConfiguredApiEndpoint('GNOMAD_V4_API_ENDPOINT', '/api/gnomad-v4');
    const params = new URLSearchParams({ chrom: c, pos37: String(pos37), ref: ref.toUpperCase(), alt: alt.toUpperCase() });
    const hinted = Number.parseInt(pos38, 10);
    if (Number.isInteger(hinted) && hinted > 0) params.set('pos38', String(hinted));
    const url = `${endpoint}?${params}`;
    try {
        const res = await fetchWithTimeout(url, {}, API_TIMEOUT_MS.gnomadV4);
        if (!res.ok) return null;
        return await res.json();
    } catch (err) {
        return null;
    }
}

async function fetchClinvarRegionVariants(chrom, pos, windowSize = 10) {
    const c = String(chrom || '').replace(/^chr/i, '').toUpperCase();
    const p = Number(pos);
    if (!c || !Number.isFinite(p)) return [];
    const endpoint = getConfiguredApiEndpoint('CLINVAR_REGION_API_ENDPOINT', '/api/clinvar-region');
    const params = new URLSearchParams({ chrom: c, pos: String(p), window: String(windowSize) });
    const res = await fetchWithTimeout(`${endpoint}?${params}`, {}, API_TIMEOUT_MS.clinvar);
    if (!res.ok) throw new Error(`ClinVar region proxy error: ${res.status}`);
    const data = await res.json();
    if (data?.error) throw new Error(data.error);
    return { variants: data.variants || [], total: data.total ?? (data.variants || []).length };
}

async function fetchClinvarGeneVariants(gene, retmax = 500) {
    const safeGene = String(gene || '').replace(/[^A-Za-z0-9\-_.]/g, '');
    if (!safeGene) return [];
    const endpoint = getConfiguredApiEndpoint('CLINVAR_GENE_API_ENDPOINT', '/api/clinvar-gene');
    const params = new URLSearchParams({ gene: safeGene, retmax: String(retmax) });
    const res = await fetchWithTimeout(`${endpoint}?${params}`, {}, API_TIMEOUT_MS.clinvar);
    if (!res.ok) throw new Error(`ClinVar gene proxy error: ${res.status}`);
    const data = await res.json();
    if (data?.error) throw new Error(data.error);
    return data.variants || [];
}

async function fetchClinvarProteinVariants(gene, changeForms, retmax = 0) {
    const safeGene = String(gene || '').replace(/[^A-Za-z0-9\-_.]/g, '');
    const change = (Array.isArray(changeForms) ? changeForms : [changeForms])
        .map((s) => String(s || '').replace(/[^A-Za-z0-9*+\->_]/g, ''))
        .filter((s) => /[A-Za-z0-9]/.test(s))
        .join(',');
    if (!safeGene || !change) return { variants: [], total: 0, notFound: [] };
    const endpoint = getConfiguredApiEndpoint('CLINVAR_PROTEIN_API_ENDPOINT', '/api/clinvar-protein');
    const params = new URLSearchParams({ gene: safeGene, change });
    if (retmax) params.set('retmax', String(retmax));
    const res = await fetchWithTimeout(`${endpoint}?${params}`, {}, API_TIMEOUT_MS.clinvar);
    if (!res.ok) throw new Error(`ClinVar protein proxy error: ${res.status}`);
    const data = await res.json();
    if (data?.error) throw new Error(data.error);
    // `notFound`: the words ClinVar said it has never seen (and dropped).
    return { variants: data.variants || [], total: data.total ?? (data.variants || []).length,
        notFound: Array.isArray(data.notFound) ? data.notFound : [] };
}

async function fetchClinvarVariant(variationId) {
    if (!variationId || !/^\d+$/.test(String(variationId))) return null;
    const endpoint = getConfiguredApiEndpoint('CLINVAR_VARIANT_API_ENDPOINT', '/api/clinvar-variant');
    const params = new URLSearchParams({ id: String(variationId) });
    const res = await fetchWithTimeout(`${endpoint}?${params}`, {}, API_TIMEOUT_MS.clinvar);
    if (!res.ok) throw new Error(`ClinVar variant proxy error: ${res.status}`);
    const data = await res.json();
    if (data?.error) throw new Error(data.error);
    if (data?.record && String(data.record.variationId) !== String(variationId)) throw new Error('ClinVar returned a different variation ID');
    return data;
}
function appendEvidenceDetails(parent, title) {
    const details = document.createElement('details');
    details.className = 'evidence-details';
    const summary = document.createElement('summary');
    summary.textContent = title;
    details.appendChild(summary);
    parent.appendChild(details);
    return details;
}

function appendEvidenceText(parent, value, className = 'evidence-note') {
    const paragraph = document.createElement('p');
    paragraph.className = className;
    paragraph.textContent = value;
    parent.appendChild(paragraph);
    return paragraph;
}

function appendEvidenceLink(parent, label, url) {
    const link = document.createElement('a');
    link.href = url;
    link.textContent = label;
    link.target = '_blank';
    link.rel = 'noopener noreferrer';
    parent.appendChild(link);
    return link;
}

function scvAccession(submission) {
    const { accession, version } = submission;
    if (!/^SCV\d+$/.test(accession)) return '';
    return /^\d+$/.test(version) ? `${accession}.${version}` : accession;
}

function clinvarConditionLabel(condition) {
    return condition.name || condition.identifiers.map(ref => `${ref.db} ${ref.id}`).join(', ');
}

function groupClinvarSubmissions(submissions) {
    const groups = new Map();
    const reviewedByPanel = submission => /expert panel|practice guideline/i.test(submission.reviewStatus);
    const ordered = [...submissions].sort((a, b) => Number(reviewedByPanel(b)) - Number(reviewedByPanel(a)));
    for (const submission of ordered) {
        // Keep the whole submitted condition set together. If the XML provides
        // a mapped MedGen identifier, names that refer to it share a group.
        const keys = submission.conditions.map(condition => {
            const medgen = condition.identifiers.find(ref => ref.db === 'MedGen');
            if (medgen) return `MedGen:${medgen.id}`;
            const identifiers = condition.identifiers.map(ref => `${ref.db}:${ref.id}`).sort();
            return identifiers[0] || `${condition.type}:${condition.name.toLowerCase()}`;
        });
        const labels = [...new Set(submission.conditions.map(clinvarConditionLabel).filter(Boolean))];
        const conditionSet = [...new Set(keys)].sort();
        const classifications = submission.classifications.length ? submission.classifications : [null];
        for (const classification of classifications) {
            const type = classification?.type || 'unclassified';
            const key = JSON.stringify([type, conditionSet]);
            if (!groups.has(key)) groups.set(key, { type, labels, entries: [] });
            groups.get(key).entries.push({ submission, classification });
        }
    }
    return groups.values();
}

function appendClinvarSubmission(parent, submission, classification) {
    const participation = submission.contributesToAggregate === true ? 'Counts toward ClinVar aggregate'
        : submission.contributesToAggregate === false ? 'Outside ClinVar aggregate' : '';
    const label = [
        submission.submitter || scvAccession(submission) || 'ClinVar submission',
        classification?.description, classification?.lastEvaluated, participation
    ].filter(Boolean).join(' · ');
    const entry = appendEvidenceDetails(parent, label);
    const accession = scvAccession(submission);
    if (accession) {
        const term = encodeURIComponent(`${submission.accession}[clv_acc]`);
        appendEvidenceLink(entry, `ClinVar submission ${accession} ↗`, `https://www.ncbi.nlm.nih.gov/clinvar/?term=${term}`);
    }
    if (submission.reviewStatus) appendEvidenceText(entry, `Review status · ${submission.reviewStatus}`);
    if (submission.assertionCriteria.length) appendEvidenceText(entry, `Assertion criteria · ${submission.assertionCriteria.join(' · ')}`);
    if (submission.studyName) appendEvidenceText(entry, submission.studyName, 'evidence-heading');
    if (submission.studyDescription) appendEvidenceText(entry, submission.studyDescription, 'evidence-comment');
    const impact = [classification?.assertionType, classification?.clinSig, classification?.drugs].filter(Boolean);
    if (impact.length) appendEvidenceText(entry, `Clinical impact · ${impact.join(' · ')}`);
    for (const [heading, lines] of [
        ['Classification rationale', submission.classificationComments],
        ['Other submission comments', submission.submitterComments]
    ]) {
        if (!lines.length) continue;
        appendEvidenceText(entry, heading, 'evidence-heading');
        for (const line of lines) appendEvidenceText(entry, line, 'evidence-comment');
    }
    if (submission.observations.length) {
        const observations = appendEvidenceDetails(entry, `Observations (${submission.observations.length})`);
        for (const observation of submission.observations) {
            const label = [observation.origin, ...observation.methodTypes].filter(Boolean).join(' · ');
            if (label) appendEvidenceText(observations, label, 'evidence-heading');
            const observedConditions = (observation.conditions ?? []).map(clinvarConditionLabel).filter(Boolean);
            if (observedConditions.length) appendEvidenceText(observations, `Observed conditions · ${observedConditions.join(' · ')}`);
            for (const item of observation.descriptions) {
                appendEvidenceText(observations, [item.type, item.text, item.source].filter(Boolean).join(' · '), 'evidence-comment');
            }
            for (const comment of observation.comments) appendEvidenceText(observations, comment, 'evidence-comment');
        }
    }
    for (const [scope, heading] of [
        ['variant_evidence', 'Variant-evidence citations'],
        ['assertion_method', 'Assertion-method citations'],
        ['general', 'Other submission citations']
    ]) {
        const citations = submission.citations.filter(c => c.scope === scope && /^[1-9]\d{0,8}$/.test(c.pmid));
        if (!citations.length) continue;
        appendEvidenceText(entry, heading, 'evidence-heading');
        const links = document.createElement('div');
        links.className = 'evidence-links';
        for (const { pmid } of citations) appendEvidenceLink(links, `PMID ${pmid} ↗`, `https://pubmed.ncbi.nlm.nih.gov/${pmid}/`);
        entry.appendChild(links);
    }
}

function appendClinvarSubmissions(parent, record) {
    if (!Array.isArray(record.submissions)) {
        appendEvidenceText(parent, 'Submission evidence unavailable from the ClinVar proxy.');
        return;
    }
    const details = appendEvidenceDetails(parent, `Submission evidence (${record.submissions.length})`);
    if (record.record?.reportedSubmissionCount > record.submissions.length) {
        appendEvidenceText(details, `The VCV reports ${record.record.reportedSubmissionCount} submissions. Its XML included ${record.submissions.length}.`);
    }
    if (!record.submissions.length) {
        appendEvidenceText(details, 'ClinVar returned no individual submission records.');
        return;
    }
    appendEvidenceText(details, 'Comments are the submitters’ interpretations. Aggregate participation comes from ClinVar.');
    const typeLabels = {
        germline: 'Germline pathogenicity', somatic: 'Somatic clinical impact', oncogenicity: 'Somatic oncogenicity',
        unclassified: 'Unclassified'
    };
    for (const { type, labels, entries } of groupClinvarSubmissions(record.submissions)) {
        const group = document.createElement('section');
        group.className = 'clinvar-submission-group';
        const heading = document.createElement('h4');
        heading.textContent = `${typeLabels[type] || typeLabels.unclassified} — ${labels.join(' + ') || 'Condition unavailable'}`;
        group.appendChild(heading);
        for (const { submission, classification } of entries) appendClinvarSubmission(group, submission, classification);
        details.appendChild(group);
    }
}

function getClinvarVariantText(variant) {
    return [
        variant?.title,
        variant?.molecularConsequence,
        variant?.variationName
    ].filter(Boolean).join(' ');
}

function isSynonymousClinvarVariant(variant) {
    const text = getClinvarVariantText(variant).toLowerCase();
    return /\bsynonymous\b/.test(text) || /\bp\.\s*\(?=\)?/.test(text) || /\bp\.\s*[a-z]{1,3}\d+=/i.test(text);
}

function isTruncatingClinvarVariant(variant) {
    const text = getClinvarVariantText(variant).toLowerCase();
    return /\b(?:nonsense|frameshift|frame[- ]shift|stop[- ]gained|stop gained|stop_gained|protein truncating|truncating)\b/.test(text)
        || /\bp\.\s*\(?[a-z]{1,3}\d+(?:ter|\*|x)\)?/i.test(text)
        || /\bp\.\s*\(?[a-z]{1,3}\d+[a-z]{0,3}fs/i.test(text)
        || /\b(?:fs|ter|\*)\d*\b/i.test(text);
}

function isBelowAxisVariant(variant) {
    if (isSynonymousClinvarVariant(variant)) return true;
    const c = String(variant?.germline || '').toLowerCase();
    return c.includes('benign') && !c.includes('pathogenic');
}

// Classify the sequence-change kind of a ClinVar record from the HGVS tokens in
// its title/variation name: 'delins' | 'del' | 'dup' | 'ins' | 'inv' | null.
// Only text inside c./g./n./p. tokens is inspected, so a gene symbol that happens
// to contain "del" or "ins" (DELE1, INSR) can never misclassify a substitution.
// Repeat notation ("c.1516ATC[1] (p.Ile507del)") is caught via its p. token.
function parseClinvarEventKind(text) {
    const tokens = String(text || '').match(/\b[cgnp]\.\S+/gi);
    if (!tokens) return null;
    const s = tokens.join(' ').toLowerCase();
    if (s.includes('delins')) return 'delins';
    if (s.includes('del')) return 'del';
    if (s.includes('dup')) return 'dup';
    if (s.includes('ins')) return 'ins';
    if (s.includes('inv')) return 'inv';
    return null;
}

// Resolve the genomic span a queried variant actually affects, normalising away
// the VCF anchor base that buildVariantCoordinateTuple keeps for indels.
//
// ClinVar's region records place a deletion at its first *deleted* base while a
// VCF-anchored tuple points at the untouched base 5' of it — which made the query
// diamond in the nearby-variants plot sit one base off from ClinVar's own record
// of the same deletion. Returns { kind, start, stop } in the same convention
// ClinVar displays: del/dup/delins/inv span the affected bases; an insertion
// spans its two flanking bases. Substitutions pass through unchanged.
function getQueryAffectedSpan(tuple) {
    if (!tuple) return null;
    const pos = Number(tuple.pos);
    if (!Number.isFinite(pos)) return null;
    const ref = String(tuple.ref || '').toUpperCase();
    const alt = String(tuple.alt || '').toUpperCase();

    // MAF-style rows spell an absent allele as "" (from "-" / "."): the position
    // is already the first deleted base (del) or the left flank (ins).
    if (!ref && alt) return { kind: 'ins', start: pos, stop: pos + 1 };
    if (ref && !alt) return { kind: 'del', start: pos, stop: pos + ref.length - 1 };

    // VCF-anchored indel: trim the shared context bases to find the real event.
    // Suffix first, then prefix, so an event inside a repeat run left-aligns the
    // same way the app's VCF normalisation does.
    if (ref && alt && ref.length !== alt.length && /^[ACGTN]+$/.test(ref) && /^[ACGTN]+$/.test(alt)) {
        let s = 0, rEnd = ref.length, aEnd = alt.length;
        while (rEnd > 0 && aEnd > 0 && ref[rEnd - 1] === alt[aEnd - 1]) { rEnd--; aEnd--; }
        while (s < rEnd && s < aEnd && ref[s] === alt[s]) s++;
        const refCore = rEnd - s;
        if (refCore === 0) return { kind: 'ins', start: pos + s - 1, stop: pos + s };
        if (aEnd - s === 0) return { kind: 'del', start: pos + s, stop: pos + s + refCore - 1 };
        return { kind: 'delins', start: pos + s, stop: pos + s + refCore - 1 };
    }

    // HGVS-parsed tuples already carry the affected span in start/end.
    const start = Number(tuple.start), end = Number(tuple.end);
    const kind = tuple.type === 'sub' || tuple.type === 'region' || !tuple.type ? 'sub' : tuple.type;
    return {
        kind,
        start: Number.isFinite(start) ? start : pos,
        stop: Number.isFinite(end) ? end : (Number.isFinite(start) ? start : pos)
    };
}

// Return the Watson-Crick complement of a single DNA base, or '' if not A/C/G/T.
function complementBase(b) {
    return { A: 'T', T: 'A', C: 'G', G: 'C' }[String(b || '').toUpperCase()] || '';
}

// Normalise a cDNA HGVS string for comparison across sources. Strips any accession
// prefix and the optionally spelled-out reference bases, so the user's
// "c.2319_2321delAAT" and ClinVar's "c.2319_2321del" compare equal. Inserted bases
// are kept, because insAA and insTT are genuinely different variants.
function normalizeCdnaForMatch(cdna) {
    let s = String(cdna || '').trim().toLowerCase().replace(/\s+/g, '');
    const colon = s.lastIndexOf(':');
    if (colon !== -1) s = s.slice(colon + 1);
    if (!/^[cn]\./.test(s)) return '';
    s = s.replace(/^[cn]\./, 'c.');
    s = s.replace(/del[acgt]+(?=ins)/, 'del');
    s = s.replace(/(del|dup|inv)[acgt]+$/, '$1');
    return s;
}

// Locate the ClinVar region-pull entry that corresponds to the exact queried
// variant (same genomic position and substitution). This is used as a fallback
// when MyVariant.info carries no `clinvar` block for the variant even though
// ClinVar itself has an entry — the per-variant lookup otherwise shows "N/A".
//
// variants: array of region-pull records ({ id, title, variationName, pos, germline }).
// tuple:    queried variant ({ pos, ref, alt }) from buildVariantCoordinateTuple.
//
// Matching is intentionally conservative: only single-nucleotide substitutions
// are recovered, and the substitution bases in the ClinVar title must match the
// queried alleles (allowing for transcript-strand complementation on minus-strand
// genes). When two SNVs share a position (e.g. G>C and G>A) the allele check
// disambiguates; if no entry's alleles match, no fallback is applied.
//
// cdnaForms: optional list of the queried variant's cDNA HGVS strings. Indels have
// no ref/alt to compare, and their genomic coordinates differ between HGVS (3'-shifted)
// and ClinVar's own representation, so they are matched on the c. notation in the
// record title instead — which is exactly how a user would recognise the record.
function findExactClinvarRegionMatch(variants, tuple, cdnaForms) {
    if (!Array.isArray(variants) || !tuple || !tuple.pos) return null;
    const pos = Number(tuple.pos);
    const ref = String(tuple.ref || '').toUpperCase();
    const alt = String(tuple.alt || '').toUpperCase();
    if (!/^[ACGT]$/.test(ref) || !/^[ACGT]$/.test(alt)) {
        // Non-SNV: fall back to cDNA-notation matching when forms were supplied.
        const wanted = new Set(
            (Array.isArray(cdnaForms) ? cdnaForms : [cdnaForms])
                .map(normalizeCdnaForMatch)
                .filter(Boolean)
        );
        if (wanted.size === 0) return null;
        for (const v of variants) {
            const text = [v.title, v.variationName].filter(Boolean).join(' ');
            const tokens = text.match(/c\.[A-Za-z0-9_>+*\-]+/gi) || [];
            if (tokens.some((t) => wanted.has(normalizeCdnaForMatch(t)))) return v;
        }
        return null;
    }

    const refC = complementBase(ref);
    const altC = complementBase(alt);
    const candidates = variants.filter((v) => Number(v.pos) === pos);

    for (const v of candidates) {
        const text = [v.title, v.variationName].filter(Boolean).join(' ');
        const m = text.match(/([ACGT])\s*>\s*([ACGT])/i);
        if (!m) continue;
        const tRef = m[1].toUpperCase();
        const tAlt = m[2].toUpperCase();
        if ((tRef === ref && tAlt === alt) || (tRef === refC && tAlt === altC)) {
            return v;
        }
    }
    return null;
}

function parseProteinPos(text) {
    // Handle both p.Arg273His and p.(Arg273His) (predicted-effect parenthesised form)
    const m = String(text || '').match(/\bp\.\(?(?:[A-Za-z*?]{1,5})?(\d+)/i);
    return m ? Number(m[1]) : null;
}

// Parse a missense protein change from arbitrary text (a ClinVar title, an HGVS
// p. string, or a bare "G34R") into a normalised single-letter key {ref, pos, alt}.
// Accepts three-letter (Gly34Arg / p.(Gly34Arg)) and single-letter (G34R) forms.
// Returns null for anything that is not a simple amino-acid substitution
// (frameshifts, indels, synonymous, etc.) — those are not "same protein change".
//
// The new residue has to END the change. A frameshift is written with the same
// opening — p.Gln1756ProfsTer74 — and reading only that far made it the
// missense Q1756P: a different variant, whose ClinVar records and papers were
// then shown as this one's.
function parseProteinChange(text) {
    const s = String(text || '');
    // Three-letter form, optionally wrapped in p.( ) — e.g. "p.(Gly34Arg)".
    let m = s.match(/p\.\(?([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*)(?![A-Za-z*])/);
    if (m) {
        const ref = aaThreeToSingle(m[1]);
        const alt = m[3] === '*' ? '*' : aaThreeToSingle(m[3]);
        if (ref && alt) return { ref, pos: Number(m[2]), alt };
    }
    // Bare three-letter form without the "p." prefix — e.g. "Gly34Arg".
    m = s.match(/\b([A-Za-z]{3})(\d+)([A-Za-z]{3})\b/);
    if (m) {
        const ref = aaThreeToSingle(m[1]);
        const alt = aaThreeToSingle(m[3]);
        if (ref && alt) return { ref, pos: Number(m[2]), alt };
    }
    // Single-letter form — e.g. "G34R" or "p.G34R"; a stop is "R213*".
    m = s.match(/\bp?\.?([A-Z])(\d+)(?:([A-Z])\b|(\*)(?![\w*]))/);
    if (m) return { ref: m[1].toUpperCase(), pos: Number(m[2]), alt: (m[3] || m[4]).toUpperCase() };
    return null;
}

/*
 * The short name of a protein change that ClinVar's search and the literature
 * search (LitVar) both understand, or '' when the change has none.
 *
 *   p.Val600Glu          ->  V600E
 *   p.Arg213Ter, p.R213* ->  R213X
 *   p.Gln1756ProfsTer74  ->  Q1756fs
 *   p.Pro153fs           ->  P153fs
 *
 * A frameshift is indexed by the residue where the frame shifts: "Q1756fs" is
 * ClinVar's own protein-change name for it and the form LitVar resolves. The
 * new residue and the distance to the stop are detail neither search can use
 * ("BRCA1 Q1756Pfs*74" finds nothing in LitVar and, the asterisk being a
 * wildcard, 85,659 records in ClinVar).
 *
 * A stop is searched under its old one-letter name. Measured against the live
 * services: "TP53 R213X" is one ClinVar record, the LitVar entity with the
 * papers, and a term PubMed knows; "p.Arg213*" (snpEff's spelling) is 6,089
 * ClinVar records and nothing in LitVar; "p.Arg213Ter" is unknown to PubMed.
 *
 * Everything else — in-frame indels, extensions, stop-loss, synonymous —
 * returns '' and the caller searches by the full p. string instead, which is
 * what those already did.
 */
function proteinSearchTerm(proteinText) {
    const text = String(proteinText || '');
    const at = text.toLowerCase().lastIndexOf('p.');
    const body = (at === -1 ? text : text.slice(at + 2)).replace(/[()\s]/g, '');
    const fs = body.match(/^([A-Za-z]{3}|[A-Za-z])(\d+)(?:[A-Za-z]{3}|[A-Za-z])?fs(?:(?:Ter|\*|X)(?:\d+|\?)?)?$/i);
    if (fs) {
        const ref = fs[1].length === 3 ? aaThreeToSingle(fs[1]) : (aaSingleToThree(fs[1]) && fs[1].toUpperCase());
        return ref && ref !== '*' ? `${ref}${fs[2]}fs` : '';
    }
    // "Any amino acid" (HGVS Xaa) is searched the way it is written about: "G12X".
    const any = body.match(/^([A-Za-z]{3}|[A-Za-z])(\d+)Xaa$/i);
    if (any) {
        const ref = any[1].length === 3 ? aaThreeToSingle(any[1]) : (aaSingleToThree(any[1]) && any[1].toUpperCase());
        return ref && ref !== '*' ? `${ref}${any[2]}X` : '';
    }
    const sub = parseProteinChange(at === -1 ? body : `p.${body}`);
    if (!sub || sub.ref === '*') return '';
    return `${sub.ref}${sub.pos}${sub.alt === '*' ? 'X' : sub.alt}`;
}

// One spelling for a protein substitution typed by hand, in the three-letter
// codes MyVariant and Ensembl index: "V600E" / "val600glu" -> "Val600Glu", and
// a stop however it was written — "R213*", "R213X", "Arg213*", "R213Ter" ->
// "Arg213Ter" ("p.R213*" used to be sent on as typed and matched nothing).
// Anything else (frameshifts, in-frame indels, ...) is returned unchanged.
function normalizeProteinSubstitution(body) {
    const m = String(body || '').match(/^([A-Za-z]{3}|[A-Za-z])(\d+)([A-Za-z]{3}|[A-Za-z]|\*)$/);
    if (!m) return body;
    const three = (aa) => {
        if (aa === '*' || /^(?:x|ter|stop)$/i.test(aa)) return 'Ter';
        if (aa.length === 1) return aaSingleToThree(aa);
        const single = aaThreeToSingle(aa);
        return single ? aaSingleToThree(single) : null;
    };
    const ref = three(m[1]);
    const alt = three(m[3]);
    return ref && alt ? `${ref}${m[2]}${alt}` : body;
}

/*
 * ── What a protein-level name comes to ──────────────────────────────────────
 *
 * A protein change does not say which bases changed, and Ensembl answers with
 * every way it knows. Two things followed from taking the first of them.
 *
 * "KRAS G12X". X is the old one-letter code for a stop — "TP53 R213X" is what
 * ClinVar and the literature call p.Arg213Ter — and in HGVS (Xaa) and in
 * oncology shorthand it is ANY amino acid: "KRAS G12X" is G12C, G12D, G12V….
 * Read as a stop it went to Ensembl as p.Gly12Ter and came back as a
 * three-base replacement of the codon, shown as the variant: stop_gained,
 * c.34_36delinsTAA, an allele nobody has reported. A stop is what was meant
 * where one base makes one (CGA -> TGA) or the stop is on record; otherwise X
 * is "any amino acid" and the codon is what the name gives.
 *
 * "KRAS G12*" — a stop, written as one — is three alleles (GGT -> TAA, TAG,
 * TGA), none on record, and Ensembl lists them in a different order from one
 * call to the next: the page showed TGA in one run and TAA in the next. With
 * several alleles and nothing known about any of them, none is "the" variant.
 */

// A change of exactly one base, in MyVariant's spelling: "chr12:g.25380277G>A".
function isSingleBaseChange(genomic) {
    return /:g\.\d+[ACGT]>[ACGT]$/i.test(String(genomic || '').trim());
}

// One spelling per allele. Ensembl gives a replaced run of bases twice over,
// as HGVS ("g.25398283_25398285delinsTTA") and, from SPDI, as
// "g.25398283ACC>TTA"; the HGVS one is kept.
function distinctAlleleSpellings(ids) {
    const seen = new Map();
    for (const id of ids || []) {
        const text = String(id || '');
        let key = text.toLowerCase();
        const delins = text.match(/^(.+:g\.)(\d+)_(\d+)delins([ACGT]+)$/i);
        const run = text.match(/^(.+:g\.)(\d+)([ACGT]+)>([ACGT]+)$/i);
        if (delins) key = `${delins[1]}${delins[2]}:${Number(delins[3]) - Number(delins[2]) + 1}:${delins[4]}`.toLowerCase();
        else if (run) key = `${run[1]}${run[2]}:${run[3].length}:${run[4]}`.toLowerCase();
        if (!seen.has(key) || delins) seen.set(key, text);
    }
    return [...seen.values()];
}

// The input wrote the new residue as "X" ("G12X", "p.Gly12X") and that was
// read as a stop. Not "G12*" or "G12Ter", which say what they mean.
function typedResidueX(rawInput, query) {
    // The second token is the change: "KRAS G12X", "KRAS:p.Gly12X".
    const change = String(rawInput || '').trim().split(/[:\s]+/)[1] || '';
    return /\dX\)?$/i.test(change) && /:p\.[A-Za-z]{3}\d+Ter$/.test(String(query || ''));
}

// `alleles`: how many distinct alleles the recoder gave for the name;
// `candidates`: their genomic spellings; `onRecord`: MyVariant holds one;
// `recordsKnown`: MyVariant answered for every one of them (a 404 is an
// answer; an outage is not, and "none on record" cannot be said after one).
//   'allele'        go on with the allele chosen
//   'any-residue'   "X" was not a stop: only the codon is known
//   'undetermined'  several alleles and no record to choose one by: only the
//                   codon. That holds whether MyVariant has none of them or
//                   could not be asked — the first allele Ensembl listed used
//                   to be shown in the second case, a different one from run
//                   to run. What is SAID differs (`recordsKnown` goes with the
//                   reading): "none on record" only where that was learned.
function proteinNameReading({ typedX = false, alleles = 1, candidates = [], onRecord = false } = {}) {
    if (onRecord) return 'allele';
    if (typedX && !candidates.some(isSingleBaseChange)) return 'any-residue';
    return alleles > 1 ? 'undetermined' : 'allele';
}

// True when two parsed protein changes describe the same amino-acid substitution.
function sameProteinChange(a, b) {
    return !!a && !!b && a.ref === b.ref && a.pos === b.pos && a.alt === b.alt;
}

// Apply a stable thematic class to each card so CSS can render distinct colors per section.
function applyCardTheme(cardEl, cardTitle) {
    if (!cardEl || !cardTitle) return;
    const key = String(cardTitle).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
    if (key) cardEl.setAttribute('data-card', key);
}

// Escape a string for safe interpolation into innerHTML.
function escapeHtml(text) {
    return String(text ?? '').replace(/[&<>"']/g, (ch) => (
        { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[ch]
    ));
}

// Return a URL that is safe to place in an href, or '' when it isn't. Only http(s)
// and mailto schemes are allowed, so untrusted values (e.g. a CIViC source URL or a
// model-supplied link) can't smuggle in `javascript:`/`data:` schemes. The result is
// NOT HTML-escaped — escape it separately when interpolating into an attribute.
function safeUrl(url) {
    const raw = String(url ?? '').trim();
    if (!raw) return '';
    try {
        const parsed = new URL(raw, window.location.href);
        return /^(https?:|mailto:)$/i.test(parsed.protocol) ? raw : '';
    } catch {
        return '';
    }
}

// Render a ClinVar review status as its 0–4 gold-star confidence rating
// (matching the stars on the ClinVar website), or '' when no status is given.
// e.g. "criteria provided, single submitter" → ★☆☆☆.
function clinvarReviewStars(status) {
    const s = String(status || '').toLowerCase();
    if (!s) return '';
    let filled = 0;
    // Check the zero-star "no assertion / no classification" statuses first: the
    // string "no assertion criteria provided" contains "criteria provided" and
    // would otherwise be miscounted as one star.
    if (s.includes('no assertion') || s.includes('no classification')) filled = 0;
    else if (s.includes('practice guideline')) filled = 4;
    else if (s.includes('expert panel')) filled = 3;
    else if (s.includes('multiple submitters')) filled = 2; // "…, no conflicts"
    else if (s.includes('criteria provided')) filled = 1; // single submitter or conflicting
    else filled = 0;
    const stars = '★'.repeat(filled) + '☆'.repeat(4 - filled);
    // display:inline overrides the card-content `span { display:block }` rule so
    // the stars sit inline next to the classification text.
    return `<span style="color:#f59e0b;display:inline" title="${escapeHtml(status)}">${stars}</span>`;
}

// Returns a color hex string for a ClinVar/CIViC pathogenicity classification.
function getPathogenicityColor(classification, variant = null) {
    if (variant && isTruncatingClinvarVariant(variant)) return '#111827';
    if (variant && isSynonymousClinvarVariant(variant)) return '#9ca3af';
    const c = String(classification || '').toLowerCase();
    if (c === 'pathogenic') return '#dc2626';
    if (c.includes('likely pathogenic')) return '#ef4444';
    if (c === 'benign') return '#16a34a';
    if (c.includes('likely benign')) return '#22c55e';
    if (c.includes('drug response')) return '#dc2626';
    if (c.includes('likely oncogenic')) return '#ef4444';
    if (c.includes('oncogenic')) return '#dc2626';
    if (c.includes('tier i ') || c.includes('tier i -') || c.endsWith('tier i')) return '#dc2626';
    if (c.includes('conflicting')) return '#f59e0b';
    if (c.includes('pathogenic')) return '#ef4444';
    if (c.includes('benign')) return '#22c55e';
    return '#f59e0b';
}

// The classification a ClinVar record should be presented under. Usually the
// germline aggregate — but when that is conflicting/absent and the record
// carries a definitive somatic call (oncogenicity, or a Tier I clinical
// impact), prefer that: BRAF V600E is germline "Conflicting classifications
// of pathogenicity" yet Oncogenic / Tier I - Strong, and amber would misread.
// Returns { label, fromSomatic } — fromSomatic marks an overridden call so
// tooltips can attribute it.
function getClinvarEffectiveClassification(variant) {
    const g = String(variant?.germline || '').trim();
    const gl = g.toLowerCase();
    const inconclusive = !g || gl.includes('conflicting') || gl.includes('not provided')
        || gl.includes('no classification') || gl.includes('other');
    if (inconclusive) {
        const onco = String(variant?.oncogenicity || '').trim();
        const somatic = String(variant?.somatic || '').trim();
        if (/oncogenic/i.test(onco) && !/benign/i.test(onco)) return { label: onco, fromSomatic: true };
        if (/tier i\b(?!i)/i.test(somatic)) return { label: somatic, fromSomatic: true };
    }
    return { label: g, fromSomatic: false };
}

// Build an SVG lollipop plot for nearby ClinVar variants.
// variants: [{id, title, germline, pos, stop?}], queryPos: integer position
// minusStrand: if true, x-axis is oriented 3'→5' genomically (i.e. c./p. increases left-to-right)
// opts.range: half-width of the displayed window (default 30)
// opts.axisLabel: coordinate label shown at left of axis ('g.' or 'p.')
// opts.querySpan: { kind, start, stop } affected span of the queried variant —
//   draws a shaded band over the affected bases and places the query marker at
//   the true event site (between the flanks, for an insertion).
//
// opts.highlightId: id of the region record that IS the queried variant — its
//   glyph gets a blue ring so the user can spot their own ClinVar record even
//   when HGVS 3'-shifting places it a base or two from the query marker.
//
// Glyphs: substitutions are circles; truncating variants (frameshift/nonsense —
// where the span is not the story) draw as an ✕; non-truncating del/dup/delins/inv
// draw as bars spanning the affected bases, and insertions as an outlined diamond
// whose tip marks the point between the two flanking bases. Stacking packs real
// horizontal extents (not rounded
// buckets), so a wide bar takes the whole row it needs and circles fill in above it.
function buildLollipopPlot(variants, queryPos, minusStrand = false, { range = 30, axisLabel = 'g.', querySpan = null, highlightId = null } = {}) {
    const NS = 'http://www.w3.org/2000/svg';
    const W = 280, ML = 18, MR = 18, PW = W - ML - MR;
    const RANGE = range;
    const STACK_SPACING = 13;
    const LOLLIPOP_OFFSET = 16;
    const MIN_AXIS_Y = 72;
    const TOP_PADDING = 20;
    const BOTTOM_PADDING = 23;
    const posToX = minusStrand
        ? (p) => ML + ((queryPos + RANGE - p) / (2 * RANGE)) * PW
        : (p) => ML + ((p - queryPos + RANGE) / (2 * RANGE)) * PW;
    const UNIT = PW / (2 * RANGE); // pixels per coordinate unit

    const SPAN_KINDS = ['del', 'dup', 'delins', 'inv'];

    // Resolve each variant's glyph and horizontal extent [x1, x2] up front.
    const plottableVariants = variants
        .map((v) => {
            // Note Number(null) === 0, which is finite — check for null/undefined
            // explicitly or a missing stop reads as coordinate 0 and a missing
            // pos as a real variant at 0.
            const posN = v.pos != null ? Number(v.pos) : NaN;
            if (!Number.isFinite(posN)) return null;
            const stopN = v.stop != null && Number.isFinite(Number(v.stop)) ? Number(v.stop) : posN;
            const truncating = isTruncatingClinvarVariant(v);
            const kind = truncating ? null : parseClinvarEventKind(getClinvarVariantText(v));
            const xA = posToX(posN), xB = posToX(stopN);
            let glyph = truncating ? 'x' : 'circle', x = xA, x1, x2;
            if (kind === 'ins') {
                glyph = 'ins';
                x = (xA + xB) / 2; // insertion sits between its flanking bases
                x1 = x - 5.5; x2 = x + 5.5;
            } else if (kind && SPAN_KINDS.includes(kind)) {
                glyph = 'bar';
                x1 = Math.min(xA, xB) - UNIT / 2;
                x2 = Math.max(xA, xB) + UNIT / 2;
                if (x2 - x1 < 6) { const mid = (x1 + x2) / 2; x1 = mid - 3; x2 = mid + 3; }
                // Open-ended spans (endpoint unknown / far outside the mapped
                // window — protein-plot rescue sets these flags) are pushed past
                // the plot edge so the bar renders with an arrow tip there.
                // openStart extends toward lower coordinates, openEnd higher.
                if (v.openStart) { if (minusStrand) x2 = W - MR + 20; else x1 = ML - 20; }
                if (v.openEnd) { if (minusStrand) x1 = ML - 20; else x2 = W - MR + 20; }
                x = (Math.max(x1, ML) + Math.min(x2, W - MR)) / 2;
            } else {
                x1 = xA - 4.5; x2 = xA + 4.5;
            }
            return { ...v, kind, glyph, x, x1, x2, stopN, belowAxis: isBelowAxisVariant(v) };
        })
        .filter((v) => v && v.x2 >= ML - 8 && v.x1 <= W - MR + 8);

    const aboveVars = plottableVariants.filter(v => !v.belowAxis);
    const belowVars = plottableVariants.filter(v => v.belowAxis);

    // Greedy interval packing: walk left to right, drop each glyph into the first
    // row whose rightmost occupant it clears (2px gap). Sets v.row; returns row count.
    const assignRows = (vs) => {
        const rowEnds = [];
        [...vs].sort((a, b) => a.x1 - b.x1 || a.x2 - b.x2).forEach((v) => {
            let r = 0;
            while (rowEnds[r] !== undefined && v.x1 <= rowEnds[r] + 2) r++;
            rowEnds[r] = v.x2;
            v.row = r;
        });
        return rowEnds.length;
    };
    // Pack the above-axis stack with a per-position type order rather than
    // global bands: truncating/frameshift sits closest to the axis, a
    // substitution goes right above any truncating it overlaps, and indel spans
    // sit above both — but where a column has none of the lower types, the next
    // type drops straight toward the axis, so sparse columns stay short and a
    // dense neighborhood (e.g. TP53 R273H) still reads in ordered layers.
    // Below-axis (benign/synonymous) stays one pool.
    const orderedAboveGroups = [
        aboveVars.filter(v => v.glyph === 'x'),
        aboveVars.filter(v => v.glyph !== 'x' && v.glyph !== 'bar' && v.glyph !== 'ins'),
        aboveVars.filter(v => v.glyph === 'bar' || v.glyph === 'ins')
    ];
    const overlapsX = (a, b) => a.x1 <= b.x2 + 2 && a.x2 >= b.x1 - 2;
    const placedAbove = [];
    const rowsAbove = []; // per-row occupancy, checked as full interval lists
    orderedAboveGroups.forEach((group, g) => {
        [...group].sort((a, b) => a.x1 - b.x1 || a.x2 - b.x2).forEach((v) => {
            // Never below an overlapping earlier-type glyph; otherwise as low as fits.
            let r = 0;
            for (const p of placedAbove) if (p.group < g && overlapsX(v, p)) r = Math.max(r, p.row + 1);
            while (rowsAbove[r] && rowsAbove[r].some((p) => overlapsX(v, p))) r++;
            v.row = r;
            const rec = { x1: v.x1, x2: v.x2, row: r, group: g };
            placedAbove.push(rec);
            (rowsAbove[r] = rowsAbove[r] || []).push(rec);
        });
    });
    const maxStackAbove = Math.max(1, rowsAbove.length);
    const maxStackBelow = assignRows(belowVars);

    const AY = Math.max(MIN_AXIS_Y, TOP_PADDING + LOLLIPOP_OFFSET + (maxStackAbove - 1) * STACK_SPACING);
    const belowH = maxStackBelow > 0 ? LOLLIPOP_OFFSET + (maxStackBelow - 1) * STACK_SPACING + 14 : 0;
    const H = AY + Math.max(BOTTOM_PADDING, belowH);

    const svg = document.createElementNS(NS, 'svg');
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('width', '100%');
    svg.setAttribute('height', String(H));
    svg.style.display = 'block';
    svg.style.overflow = 'visible';

    // Tap/click detail line under the plot. SVG <title> tooltips are hover-only,
    // so on touch screens tapping a glyph is the only way to read a variant's
    // details. Tapping the same glyph again — or empty plot area — dismisses it.
    const wrap = document.createElement('div');
    wrap.appendChild(svg);
    const detail = document.createElement('div');
    detail.style.cssText = 'font-size:0.72rem;line-height:1.35;margin-top:2px;color:#374151;';
    detail.hidden = true;
    wrap.appendChild(detail);
    let selectedGlyphId = null;
    const clearDetail = () => { detail.hidden = true; detail.textContent = ''; selectedGlyphId = null; };
    svg.addEventListener('click', clearDetail);
    const attachTapDetail = (glyphEl, v, text) => {
        glyphEl.addEventListener('click', (ev) => {
            ev.stopPropagation();
            if (selectedGlyphId === v.id) { clearDetail(); return; }
            selectedGlyphId = v.id;
            detail.style.color = '#374151';
            detail.textContent = `${text} `;
            if (v.id) {
                const a = document.createElement('a');
                a.href = `https://www.ncbi.nlm.nih.gov/clinvar/variation/${encodeURIComponent(v.id)}/`;
                a.target = '_blank'; a.rel = 'noopener noreferrer';
                a.textContent = 'ClinVar ↗';
                detail.appendChild(a);
            }
            detail.hidden = false;
        });
    };
    // On hover-less devices nothing suggests the glyphs are interactive — say so.
    if (plottableVariants.length > 0 && typeof window !== 'undefined'
        && typeof window.matchMedia === 'function' && window.matchMedia('(hover: none)').matches) {
        detail.style.color = '#9ca3af';
        detail.textContent = 'Tap a variant for details';
        detail.hidden = false;
    }

    // Shaded band over the bases the queried variant affects (multi-base events).
    // Drawn first so everything else sits on top of it.
    if (querySpan && SPAN_KINDS.includes(querySpan.kind) && Number.isFinite(Number(querySpan.start)) && Number.isFinite(Number(querySpan.stop))) {
        const bxA = posToX(Number(querySpan.start)), bxB = posToX(Number(querySpan.stop));
        const bx1 = Math.max(ML - 2, Math.min(bxA, bxB) - UNIT / 2);
        const bx2 = Math.min(W - MR + 2, Math.max(bxA, bxB) + UNIT / 2);
        if (bx2 > bx1) {
            const band = document.createElementNS(NS, 'rect');
            band.setAttribute('x', String(bx1)); band.setAttribute('y', String(TOP_PADDING - 4));
            band.setAttribute('width', String(bx2 - bx1)); band.setAttribute('height', String(AY - TOP_PADDING + 10));
            band.setAttribute('fill', '#3b82f6'); band.setAttribute('opacity', '0.08');
            svg.appendChild(band);
            const axisSeg = document.createElementNS(NS, 'rect');
            axisSeg.setAttribute('x', String(bx1)); axisSeg.setAttribute('y', String(AY - 1.5));
            axisSeg.setAttribute('width', String(bx2 - bx1)); axisSeg.setAttribute('height', '3');
            axisSeg.setAttribute('fill', '#3b82f6'); axisSeg.setAttribute('opacity', '0.35');
            svg.appendChild(axisSeg);
        }
    }

    // X axis line
    const axis = document.createElementNS(NS, 'line');
    axis.setAttribute('x1', String(ML)); axis.setAttribute('y1', String(AY));
    axis.setAttribute('x2', String(W - MR)); axis.setAttribute('y2', String(AY));
    axis.setAttribute('stroke', '#cbd5e1'); axis.setAttribute('stroke-width', '1');
    svg.appendChild(axis);

    // Axis coordinate label (g. or p.) at left of axis
    const axisLabelEl = document.createElementNS(NS, 'text');
    axisLabelEl.setAttribute('x', String(ML - 2)); axisLabelEl.setAttribute('y', String(AY + 4));
    axisLabelEl.setAttribute('text-anchor', 'end'); axisLabelEl.setAttribute('font-size', '7');
    axisLabelEl.setAttribute('fill', '#94a3b8'); axisLabelEl.textContent = axisLabel;
    svg.appendChild(axisLabelEl);

    // Subtle directional hints flanking the axis
    const upHint = document.createElementNS(NS, 'text');
    upHint.setAttribute('x', String(ML + 1)); upHint.setAttribute('y', String(AY - 3));
    upHint.setAttribute('font-size', '6'); upHint.setAttribute('fill', '#e2e8f0');
    upHint.textContent = '↑ path';
    svg.appendChild(upHint);
    const dnHint = document.createElementNS(NS, 'text');
    dnHint.setAttribute('x', String(ML + 1)); dnHint.setAttribute('y', String(AY + 22));
    dnHint.setAttribute('font-size', '6'); dnHint.setAttribute('fill', '#e2e8f0');
    dnHint.textContent = '↓ benign';
    svg.appendChild(dnHint);

    // Ticks and labels at -range, -range/2, 0, +range/2, +range
    [-RANGE, -RANGE / 2, 0, RANGE / 2, RANGE].forEach((o) => {
        const x = posToX(queryPos + (minusStrand ? -o : o));
        const tick = document.createElementNS(NS, 'line');
        tick.setAttribute('x1', String(x)); tick.setAttribute('y1', String(AY));
        tick.setAttribute('x2', String(x)); tick.setAttribute('y2', String(AY + 4));
        tick.setAttribute('stroke', '#94a3b8'); tick.setAttribute('stroke-width', '1');
        svg.appendChild(tick);
        const lbl = document.createElementNS(NS, 'text');
        lbl.setAttribute('x', String(x)); lbl.setAttribute('y', String(AY + 13));
        lbl.setAttribute('text-anchor', 'middle'); lbl.setAttribute('font-size', '7');
        lbl.setAttribute('fill', '#64748b');
        lbl.textContent = o === 0 ? '0' : (o > 0 ? `+${o}` : String(o));
        svg.appendChild(lbl);
    });

    // Query position marker: blue diamond on axis. An insertion query sits
    // between its two flanking bases, not on either of them.
    const qx = querySpan && querySpan.kind === 'ins' && Number.isFinite(Number(querySpan.stop))
        ? (posToX(Number(querySpan.start)) + posToX(Number(querySpan.stop))) / 2
        : posToX(queryPos);
    const dia = document.createElementNS(NS, 'polygon');
    dia.setAttribute('points', `${qx},${AY - 5} ${qx + 4},${AY} ${qx},${AY + 5} ${qx - 4},${AY}`);
    dia.setAttribute('fill', '#3b82f6');
    svg.appendChild(dia);

    // Legend — the Truncating swatch is an ✕, matching its plot glyph
    [['#111827', 'Truncating'], ['#dc2626', 'Pathogenic/LP'], ['#16a34a', 'Benign/LB'], ['#f59e0b', 'VUS/Other'], ['#9ca3af', 'Synonymous']].forEach(([col, lbl], i) => {
        const lx = 5 + i * 54;
        if (lbl === 'Truncating') {
            const lc = document.createElementNS(NS, 'path');
            lc.setAttribute('d', `M ${lx - 3} 4 L ${lx + 3} 10 M ${lx - 3} 10 L ${lx + 3} 4`);
            lc.setAttribute('stroke', col); lc.setAttribute('stroke-width', '2');
            lc.setAttribute('stroke-linecap', 'round'); lc.setAttribute('fill', 'none');
            svg.appendChild(lc);
        } else {
            const lc = document.createElementNS(NS, 'circle');
            lc.setAttribute('cx', String(lx)); lc.setAttribute('cy', '7');
            lc.setAttribute('r', '4'); lc.setAttribute('fill', col);
            svg.appendChild(lc);
        }
        const lt = document.createElementNS(NS, 'text');
        lt.setAttribute('x', String(lx + 7)); lt.setAttribute('y', '11');
        lt.setAttribute('font-size', '7.5'); lt.setAttribute('fill', '#374151');
        lt.textContent = lbl;
        svg.appendChild(lt);
    });

    // Plot each variant, stacking above or below the axis by pathogenicity
    const KIND_LABEL = { del: 'Deletion; ', dup: 'Duplication; ', ins: 'Insertion; ', delins: 'Indel (delins); ', inv: 'Inversion; ' };
    // In a crowded window (e.g. TP53 R273H) dozens of stems crossing the bands
    // turn into a solid curtain — fade them so the glyphs carry the plot.
    const stemOpacity = plottableVariants.length > 25 ? '0.3' : '0.65';
    plottableVariants.forEach((v) => {
        const effective = getClinvarEffectiveClassification(v);
        const color = getPathogenicityColor(effective.label, v);
        // Half-height of the glyph, so stems stop at its edge instead of poking through.
        const glyphHalf = v.glyph === 'bar' ? 3 : (v.glyph === 'ins' ? 6 : 5);
        let cy, stemY1, stemY2;
        if (v.belowAxis) {
            cy = AY + LOLLIPOP_OFFSET + v.row * STACK_SPACING;
            stemY1 = AY;
            stemY2 = cy - glyphHalf;
        } else {
            cy = AY - LOLLIPOP_OFFSET - v.row * STACK_SPACING;
            stemY1 = Math.max(cy + glyphHalf, 18);
            stemY2 = AY;
        }

        // Stem sits at the glyph's center, clamped into the plot for spans that
        // run off the edge of the window.
        const stemX = Math.min(Math.max(v.x, ML), W - MR);
        const stem = document.createElementNS(NS, 'line');
        stem.setAttribute('x1', String(stemX)); stem.setAttribute('y1', String(stemY1));
        stem.setAttribute('x2', String(stemX)); stem.setAttribute('y2', String(stemY2));
        stem.setAttribute('stroke', color); stem.setAttribute('stroke-width', '1.5');
        stem.setAttribute('opacity', stemOpacity);
        svg.appendChild(stem);

        let glyphEl;
        if (v.glyph === 'bar') {
            // Bar over the affected bases, clamped to the plot area. An end that
            // continues past the window — a span wider than the view, or an
            // open-ended endpoint — draws as an arrow tip instead of a rounded
            // cap, so truncation shows in the shape itself. Duplications draw
            // lighter with an outline so a dup and a del of the same span differ.
            const leftOpen = v.x1 < ML - 6, rightOpen = v.x2 > W - MR + 6;
            const bx1 = Math.max(v.x1, ML - 6), bx2 = Math.max(Math.min(v.x2, W - MR + 6), Math.max(v.x1, ML - 6) + 2);
            const y0 = cy - 3, y1 = cy + 3;
            const rightCap = rightOpen ? `L ${bx2 + 5} ${cy} L ${bx2} ${y1}` : `A 3 3 0 0 1 ${bx2} ${y1}`;
            const leftCap = leftOpen ? `L ${bx1 - 5} ${cy} L ${bx1} ${y0}` : `A 3 3 0 0 1 ${bx1} ${y0}`;
            glyphEl = document.createElementNS(NS, 'path');
            glyphEl.setAttribute('d', `M ${bx1} ${y0} L ${bx2} ${y0} ${rightCap} L ${bx1} ${y1} ${leftCap} Z`);
            if (v.kind === 'dup') {
                glyphEl.setAttribute('fill', color); glyphEl.setAttribute('fill-opacity', '0.3');
                glyphEl.setAttribute('stroke', color); glyphEl.setAttribute('stroke-width', '1.3');
                glyphEl.setAttribute('stroke-linejoin', 'round');
            } else {
                glyphEl.setAttribute('fill', color); glyphEl.setAttribute('opacity', '0.88');
            }
        } else if (v.glyph === 'x') {
            // ✕ for truncating variants. Grouped with an invisible disc so the
            // hover target (and tooltip) covers the whole mark, not just the strokes.
            glyphEl = document.createElementNS(NS, 'g');
            const cross = document.createElementNS(NS, 'path');
            cross.setAttribute('d', `M ${v.x - 3.5} ${cy - 3.5} L ${v.x + 3.5} ${cy + 3.5} M ${v.x - 3.5} ${cy + 3.5} L ${v.x + 3.5} ${cy - 3.5}`);
            cross.setAttribute('stroke', color); cross.setAttribute('stroke-width', '2.2');
            cross.setAttribute('stroke-linecap', 'round'); cross.setAttribute('fill', 'none');
            cross.setAttribute('opacity', '0.88');
            glyphEl.appendChild(cross);
            const hover = document.createElementNS(NS, 'circle');
            hover.setAttribute('cx', String(v.x)); hover.setAttribute('cy', String(cy));
            hover.setAttribute('r', '5.5'); hover.setAttribute('fill', 'transparent');
            glyphEl.appendChild(hover);
        } else if (v.glyph === 'ins') {
            // Outlined diamond (same treatment as duplications) whose axis-facing
            // tip marks the point between the two flanking bases where the
            // insertion lands — the old small caret was easy to miss.
            glyphEl = document.createElementNS(NS, 'polygon');
            glyphEl.setAttribute('points', `${v.x},${cy - 5.5} ${v.x + 5.5},${cy} ${v.x},${cy + 5.5} ${v.x - 5.5},${cy}`);
            glyphEl.setAttribute('fill', color); glyphEl.setAttribute('fill-opacity', '0.3');
            glyphEl.setAttribute('stroke', color); glyphEl.setAttribute('stroke-width', '1.5');
        } else {
            glyphEl = document.createElementNS(NS, 'circle');
            glyphEl.setAttribute('cx', String(v.x)); glyphEl.setAttribute('cy', String(cy));
            glyphEl.setAttribute('r', '4.5'); glyphEl.setAttribute('fill', color);
            glyphEl.setAttribute('opacity', '0.88');
        }
        glyphEl.setAttribute('style', 'cursor:pointer');
        const isQueried = highlightId != null && String(v.id) === String(highlightId);
        const tip = document.createElementNS(NS, 'title');
        const consequenceLabel = isTruncatingClinvarVariant(v) ? 'Truncating; '
            : (isSynonymousClinvarVariant(v) ? 'Synonymous; ' : (KIND_LABEL[v.kind] || ''));
        let posLabel = v.stopN !== Number(v.pos) ? `pos ${v.pos}–${v.stopN}` : `pos ${v.pos}`;
        if (v.openStart && v.openEnd) posLabel = 'span covers plotted region';
        else if (v.openStart || v.openEnd) posLabel += ', span continues beyond plot';
        const classLabel = effective.label
            ? `${effective.label}${effective.fromSomatic ? ' (somatic)' : ''}`
            : 'Unknown';
        const tipText = `${isQueried ? 'Queried variant — ' : ''}${consequenceLabel}${classLabel} (${posLabel}): ${v.title || v.id}`;
        tip.textContent = tipText;
        glyphEl.appendChild(tip);
        attachTapDetail(glyphEl, v, tipText);
        svg.appendChild(glyphEl);

        // Blue ring around the record that IS the queried variant, so it stands
        // out even when HGVS 3'-shifting places it off the query marker itself.
        if (isQueried) {
            const ring = document.createElementNS(NS, 'rect');
            const rx1 = Math.max(v.x1, ML - 6) - 2.5, rx2 = Math.min(v.x2, W - MR + 6) + 2.5;
            ring.setAttribute('x', String(rx1)); ring.setAttribute('y', String(cy - 6.5));
            ring.setAttribute('width', String(rx2 - rx1)); ring.setAttribute('height', '13');
            ring.setAttribute('rx', '6.5');
            ring.setAttribute('fill', 'none'); ring.setAttribute('stroke', '#3b82f6');
            ring.setAttribute('stroke-width', '1.4');
            ring.setAttribute('pointer-events', 'none');
            svg.appendChild(ring);
        }
    });

    // Mini-key for the span glyphs, only when one is actually on screen
    if (plottableVariants.some((v) => v.glyph !== 'circle')) {
        const key = document.createElementNS(NS, 'text');
        key.setAttribute('x', String(ML)); key.setAttribute('y', String(H - 2));
        key.setAttribute('font-size', '6'); key.setAttribute('fill', '#94a3b8');
        const parts = [];
        if (plottableVariants.some((v) => v.glyph === 'bar')) parts.push('▬ del/dup span');
        if (plottableVariants.some((v) => v.glyph === 'ins')) parts.push('◇ ins site');
        key.textContent = parts.join('  ');
        svg.appendChild(key);
    }

    // Note for variants without position
    const noPos = variants.filter((v) => v.pos === null || v.pos === undefined || !Number.isFinite(Number(v.pos)));
    if (noPos.length > 0) {
        const note = document.createElementNS(NS, 'text');
        note.setAttribute('x', String(W - MR)); note.setAttribute('y', String(H - 2));
        note.setAttribute('text-anchor', 'end'); note.setAttribute('font-size', '6.5');
        note.setAttribute('fill', '#94a3b8');
        note.textContent = `${noPos.length} variant${noPos.length > 1 ? 's' : ''} without position not shown`;
        svg.appendChild(note);
    }

    return wrap;
}

// Build a protein-position lollipop plot from the same nearby ClinVar variants.
// Protein positions are derived from the canonical c. number + genomic offset when
// possible (transcript-agnostic), falling back to parsing p. from the variant title.
// queryGenomicPos / queryC / minusStrand enable the genomic-offset path.
// The axis range auto-scales to the actual spread of the data.
// Returns null if no variants have parseable protein positions.
// Resolve a nearby ClinVar record's residue-space position for the protein plot.
// Exported for tests via the Node helper block.
//
// The genomic-offset mapping (residue from the canonical c. offset against the
// query) is only trusted when it lands within ±20 residues of the query — a
// larger deviation signals an intron or exon boundary in between, where the
// naive arithmetic is wrong. For span records (del/dup/delins/inv) the raw
// arithmetic is still directionally correct (genomic order maps monotonically
// to transcript order), so a span whose endpoints don't both map plausibly is
// rescued instead of dropped: a plausible endpoint anchors the bar and the far
// end is marked open (openStart/openEnd → drawn as an arrow past the plot
// edge); a span that covers the query base with neither endpoint mappable
// necessarily covers the query residue, so it renders open at both ends.
// Everything else falls back to the title's p. token (only that token — the
// full title carries transcript accessions and c. numbers that would parse as
// residues), and returns pos: null when nothing resolves.
function mapVariantToResidueSpan(v, { queryProteinPos, queryGenomicPos = null, queryC = null, minusStrand = false }) {
    const strandFactor = minusStrand ? -1 : 1;
    const haveCtx = queryGenomicPos != null && queryC != null;
    const rawResidue = (gpos) => Math.ceil((queryC + strandFactor * (Number(gpos) - queryGenomicPos)) / 3);
    const plausible = (p) => p > 0 && Math.abs(p - queryProteinPos) <= 20;

    let pos = null, stop = null, openStart = false, openEnd = false;
    const posOk = v.pos != null && Number.isFinite(Number(v.pos));
    const stopOk = v.stop != null && Number.isFinite(Number(v.stop)) && Number(v.stop) !== Number(v.pos);
    const kind = isTruncatingClinvarVariant(v) ? null : parseClinvarEventKind(getClinvarVariantText(v));
    const isSpanKind = kind !== null && ['del', 'dup', 'delins', 'inv', 'ins'].includes(kind);

    if (haveCtx && posOk && stopOk && isSpanKind) {
        const r1 = rawResidue(v.pos), r2 = rawResidue(v.stop);
        const lo = Math.min(r1, r2), hi = Math.max(r1, r2);
        if (plausible(lo) && plausible(hi)) { pos = lo; stop = hi > lo ? hi : null; }
        else if (kind !== 'ins') {
            if (plausible(lo)) { pos = lo; openEnd = true; }
            else if (plausible(hi)) { pos = hi; openStart = true; }
            else if (lo <= queryProteinPos && queryProteinPos <= hi) {
                pos = queryProteinPos; openStart = true; openEnd = true;
            }
        }
    } else if (haveCtx && posOk) {
        const p = rawResidue(v.pos);
        if (plausible(p)) pos = p;
    }
    if (pos === null && !openStart && !openEnd) {
        const pToken = (getClinvarVariantText(v).match(/\bp\.\(?\S+/i) || [])[0] || '';
        const r = parseProteinResidueRange(pToken);
        if (r) { pos = r.start; if (r.end > r.start) stop = r.end; }
    }
    return { pos, stop, openStart, openEnd };
}

function buildProteinLollipopPlot(variants, queryProteinPos, { queryGenomicPos = null, queryC = null, minusStrand = false, queryGenomicSpan = null, highlightId = null } = {}) {
    const ctx = { queryProteinPos, queryGenomicPos, queryC, minusStrand };
    const proteinVariants = variants.map(v => ({ ...v, ...mapVariantToResidueSpan(v, ctx) }));
    const withPos = proteinVariants.filter(v => v.pos !== null);
    if (withPos.length === 0) return null;

    // Round up to a tidy number so tick labels land on clean values, capped at ±10.
    const niceCeil = (n) => {
        if (n <= 5) return 5;
        const step = n <= 20 ? 5 : n <= 50 ? 10 : 25;
        return Math.min(10, Math.ceil(n / step) * step);
    };
    const maxDev = Math.max(...withPos.map(v => Math.max(
        Math.abs(v.pos - queryProteinPos),
        v.stop !== null ? Math.abs(v.stop - queryProteinPos) : 0
    )));
    const range = niceCeil(Math.max(5, maxDev + 2));

    // Residue-space span of the queried variant, for the shaded band: an in-frame
    // deletion/duplication of N bases covers ceil(N/3) residues from the query residue.
    let querySpan = null;
    if (queryGenomicSpan && ['del', 'dup', 'delins', 'inv'].includes(queryGenomicSpan.kind)
        && Number.isFinite(Number(queryGenomicSpan.start)) && Number.isFinite(Number(queryGenomicSpan.stop))) {
        const len = Math.abs(Number(queryGenomicSpan.stop) - Number(queryGenomicSpan.start)) + 1;
        querySpan = {
            kind: queryGenomicSpan.kind,
            start: queryProteinPos,
            stop: queryProteinPos + Math.max(0, Math.ceil(len / 3) - 1)
        };
    }

    return buildLollipopPlot(proteinVariants, queryProteinPos, false, { range, axisLabel: 'p.', querySpan, highlightId });
}

// Query CivicDB via the /api/civic serverless proxy (avoids browser CORS).
async function fetchCivicApiData(geneName, proteinChange) {
    if (!geneName) return null;
    const safeGene = String(geneName).replace(/[^A-Za-z0-9\-_.]/g, '');
    if (!safeGene) return null;
    try {
        const params = new URLSearchParams({ gene: safeGene });
        if (proteinChange) params.set('protein', String(proteinChange).replace(/^p\./i, ''));
        const endpoint = getConfiguredApiEndpoint('CIVIC_API_ENDPOINT', '/api/civic');
        const res = await fetchWithTimeout(appendQueryParams(endpoint, params), {}, API_TIMEOUT_MS.civic);
        if (!res.ok) return null;
        const data = await res.json();
        if (data?.error) return null;
        return data; // { gene, matchedVariant, assertions }
    } catch (e) {
        console.warn('CivicDB API fetch failed', e);
        return null;
    }
}

/**
 * Query the Biomarker–therapy (BBKB) API for FDA-approved oncology
 * biomarker/therapy combinations associated with the given gene.
 */
async function fetchBbkbBiomarkerTherapies(gene) {
    if (!gene) return { total_matched: 0, returned: 0, results: [] };
    const params = new URLSearchParams({ gene });
    const url = `https://www.drdoubleb.com/BBKB/api/biomarker.php?${params}`;
    let resp;
    try {
        resp = await fetchWithTimeout(url, {}, API_TIMEOUT_MS.bbkb);
    } catch (e) {
        console.warn('BBKB biomarker-therapy fetch failed', e);
        return { total_matched: 0, returned: 0, results: [] };
    }
    if (!resp.ok) throw new Error(`BBKB biomarker-therapy API error: ${resp.status}`);
    const data = await resp.json();
    return {
        query: data.query || { gene },
        matched_genes: data.matched_genes || [],
        total_matched: data.total_matched || 0,
        returned: data.returned || 0,
        offset: data.offset || 0,
        limit: data.limit || 100,
        generated: data.generated || '',
        results: Array.isArray(data.results) ? data.results : []
    };
}

function renderBbkbBiomarkerTherapies(panel, gene, aiExtras) {
    const linkEl = document.createElement('a');
    linkEl.href = 'https://www.drdoubleb.com/BBKB';
    linkEl.target = '_blank';
    linkEl.rel = 'noopener noreferrer';
    linkEl.textContent = 'BBKB biomarker–therapy database ↗';
    panel.appendChild(linkEl);

    const queryLabel = document.createElement('div');
    queryLabel.style.cssText = 'font-size:0.8rem;color:#6b7280;margin:2px 0 6px;';
    queryLabel.textContent = `Gene: ${gene}`;
    panel.appendChild(queryLabel);

    const resultsDiv = document.createElement('div');
    const spinner = document.createElement('div');
    spinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
    spinner.textContent = 'Loading BBKB therapy results…';
    resultsDiv.appendChild(spinner);
    panel.appendChild(resultsDiv);

    fetchBbkbBiomarkerTherapies(gene).then((data) => {
        if (aiExtras) aiExtras.bbkb_biomarker_therapies = { gene, ...data };
        const records = data.results || [];
        resultsDiv.innerHTML = '';
        if (!records.length) {
            resultsDiv.innerHTML = `<div style="font-size:0.85rem;color:#6b7280;">No BBKB biomarker–therapy records found for ${escapeHtml(gene)}.</div>`;
            return;
        }
        const countEl = document.createElement('div');
        countEl.style.cssText = 'font-size:0.85rem;font-weight:600;margin-bottom:8px;';
        countEl.textContent = `${records.length} record${records.length !== 1 ? 's' : ''}${data.total_matched && data.total_matched !== records.length ? ` (${data.total_matched} total matched)` : ''}`;
        resultsDiv.appendChild(countEl);

        const BBKB_PREVIEW = 7;
        const buildRecordEl = (rec) => {
            const wrap = document.createElement('div');
            wrap.style.cssText = 'margin-bottom:8px;padding:8px;background:#fff7f7;border:1px solid #fee2e2;border-radius:4px;font-size:0.82rem;';
            const therapies = Array.isArray(rec.therapy) ? rec.therapy.join(', ') : (rec.therapy || 'Unknown therapy');
            const generics = Array.isArray(rec.generic_components) && rec.generic_components.length ? ` (${rec.generic_components.join(', ')})` : '';
            const title = document.createElement('div');
            title.style.cssText = 'font-weight:700;color:#7f1d1d;margin-bottom:2px;';
            title.textContent = `${therapies}${generics}`;
            wrap.appendChild(title);

            const meta = [rec.tumor_type, rec.alteration, rec.therapeutic_context].filter(Boolean);
            if (meta.length) {
                const metaEl = document.createElement('div');
                metaEl.style.cssText = 'color:#374151;margin-bottom:4px;';
                metaEl.textContent = meta.join(' · ');
                wrap.appendChild(metaEl);
            }
            const extras = [rec.setting, rec.approval_status, Array.isArray(rec.fda_application_numbers) ? rec.fda_application_numbers.join(', ') : ''].filter(Boolean);
            if (extras.length) {
                const extraEl = document.createElement('div');
                extraEl.style.cssText = 'color:#6b7280;font-size:0.78rem;';
                extraEl.textContent = extras.join(' · ');
                wrap.appendChild(extraEl);
            }
            return wrap;
        };
        records.slice(0, BBKB_PREVIEW).forEach((rec) => resultsDiv.appendChild(buildRecordEl(rec)));
        if (records.length > BBKB_PREVIEW) {
            const details = document.createElement('details');
            details.style.cssText = 'margin-top:2px;';
            const summary = document.createElement('summary');
            summary.style.cssText = 'font-size:0.82rem;color:#7f1d1d;cursor:pointer;padding:4px 2px;list-style:revert;';
            summary.textContent = `Show ${records.length - BBKB_PREVIEW} more…`;
            details.appendChild(summary);
            records.slice(BBKB_PREVIEW).forEach((rec) => details.appendChild(buildRecordEl(rec)));
            resultsDiv.appendChild(details);
        }
        const note = document.createElement('div');
        note.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
        note.textContent = 'Source: BBKB biomarker–therapy API. Verify against current FDA prescribing information before clinical use.';
        resultsDiv.appendChild(note);
    }).catch(() => {
        resultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">BBKB data unavailable.</div>';
    });
}

/**
 * Query the FDA companion diagnostics API for structured drug/disease/biomarker rows
 * for the given gene. Returns the raw records array from the API response.
 */
async function fetchFdaCompanionDiagnostics(gene) {
    if (!gene) return [];
    const params = new URLSearchParams({ gene, compact: '1' });
    const url = `https://www.drdoubleb.com/companion/gene_api.php?${params}`;
    let resp;
    try {
        resp = await fetchWithTimeout(url, {}, API_TIMEOUT_MS.fda);
    } catch (e) {
        console.warn('FDA companion diagnostics fetch failed', e);
        return [];
    }
    if (!resp.ok) throw new Error(`FDA companion diagnostics API error: ${resp.status}`);
    const data = await resp.json();
    return data.records || [];
}

// ── openFDA gene-negation filter ─────────────────────────────────────────
// Many FDA oncology labels (esp. checkpoint inhibitors) carve out genes in
// the *exclusion* criteria of their indication, e.g.
//   "...with no EGFR or ALK genomic tumor aberrations"
//   "...with no sensitizing epidermal growth factor receptor (EGFR) mutation
//      or anaplastic lymphoma kinase (ALK) genomic tumor aberrations"
//   "...with no known EGFR mutations or ALK rearrangements"
//   "...for BRAF wild-type melanoma"
//   "Patients with EGFR or ALK genomic tumor aberrations should have disease
//      progression on FDA-approved therapy for these aberrations prior to
//      receiving X"   (sequencing carve-out used by pembrolizumab,
//                      atezolizumab, nivolumab, ramucirumab, etc.)
// A naive substring match treats these as positive mentions of the gene
// and floods AI review with non-matches. findOpenFdaNegationSpans() returns
// character ranges covering such phrases; openFdaGeneOnlyInNegativeContext()
// excludes a record only when *every* occurrence of the queried gene falls
// inside one of those spans, so a label that also mentions the gene
// positively elsewhere (e.g. CYRAMZA + erlotinib for EGFR exon 19) is kept.
//
// Spans are bounded by sentence terminators (. ; :) and short lazy windows
// so a trigger word in one sentence can't accidentally negate a positive
// mention several sentences later.
//
// Exercised directly by tests/openfda-filter.test.js via the Node test exports.
const OPENFDA_GENE_TOKEN = String.raw`[A-Z][A-Z0-9]{1,7}(?:[-/][A-Z0-9]{1,7})?`;
const OPENFDA_NOUN = String.raw`(?:[Aa]berration|[Aa]lteration|[Mm]utation|[Rr]earrangement|[Ff]usion|[Dd]river|[Aa]mplification)s?\b`;
const OPENFDA_NEGATION_LIST_RE = new RegExp(
    String.raw`\b(?:[Nn]o|[Ww]ithout|[Ww]hose\s+tumors?\s+(?:have\s+no|do\s+not\s+have|lack)|[Ll]acking|[Aa]bsence\s+of|[Nn]egative\s+for)\s+` +
    String.raw`[^.;:]{0,80}?\b${OPENFDA_GENE_TOKEN}\b` +
    String.raw`[^.;:]{0,80}?${OPENFDA_NOUN}` +
    String.raw`(?:\s+(?:or|and)\s+[^.;:]{0,80}?\b${OPENFDA_GENE_TOKEN}\b[^.;:]{0,80}?${OPENFDA_NOUN})*`,
    'g'
);
const OPENFDA_WILDTYPE_TRAIL_RE = new RegExp(
    String.raw`\b${OPENFDA_GENE_TOKEN}[- ]wild[- ]?type\b`,
    'g'
);
const OPENFDA_WILDTYPE_LEAD_RE = new RegExp(
    String.raw`\bwild[- ]?type\s+${OPENFDA_GENE_TOKEN}\b`,
    'g'
);
const OPENFDA_PRIOR_THERAPY_RE = new RegExp(
    String.raw`\b[Pp]atients\s+with\s+[^.;:]{0,150}?\b${OPENFDA_GENE_TOKEN}\b` +
    String.raw`[^.;:]{0,200}?${OPENFDA_NOUN}` +
    String.raw`[^.;:]{0,150}?should\s+have\s+(?:disease\s+)?progression\s+on\s+FDA[- ]approved\s+therapy`,
    'g'
);
// "anti-<GENE>" / "anti‑<GENE>" / "anti <GENE>" — almost always refers to a
// prior therapy class (e.g. "previously treated with ... an anti-EGFR
// therapy" in Fruzaqla, Stivarga, Lonsurf for chemo-refractory mCRC).
// EGFR/HER2/VEGF-targeted labels themselves describe their drug as an
// "EGFR antagonist" / "HER2-directed antibody" / etc., not "anti-X", so
// this pattern doesn't suppress true positives. Includes regular hyphen
// (U+002D) and non-breaking hyphen (U+2011) seen in FDA label text.
const OPENFDA_ANTI_GENE_RE = new RegExp(
    String.raw`\banti[\-‑ ]${OPENFDA_GENE_TOKEN}\b`,
    'g'
);

function findOpenFdaNegationSpans(text) {
    if (!text) return [];
    const spans = [];
    const regexes = [
        OPENFDA_NEGATION_LIST_RE,
        OPENFDA_WILDTYPE_TRAIL_RE,
        OPENFDA_WILDTYPE_LEAD_RE,
        OPENFDA_PRIOR_THERAPY_RE,
        OPENFDA_ANTI_GENE_RE,
    ];
    for (const re of regexes) {
        re.lastIndex = 0;
        let m;
        while ((m = re.exec(text)) !== null) {
            spans.push({ start: m.index, end: m.index + m[0].length });
        }
    }
    return spans;
}

function openFdaGeneOnlyInNegativeContext(text, gene) {
    if (!text || !gene) return false;
    const positions = [];
    let i = 0;
    while ((i = text.indexOf(gene, i)) !== -1) {
        positions.push(i);
        i += gene.length;
    }
    if (positions.length === 0) return false;
    const spans = findOpenFdaNegationSpans(text);
    if (spans.length === 0) return false;
    return positions.every(pos => spans.some(s => pos >= s.start && pos < s.end));
}

// ── openFDA word-boundary filter ─────────────────────────────────────────
// openFDA's search engine is a free-text substring match, so a query for the
// gene "MET" also returns labels where the three letters merely sit inside a
// larger word — e.g. the diabetes brand AVANDAMET, the drug METHOTREXATE, or
// the homeopathic ingredient METALICUM ("Argentum metalicum"). None of those
// are the MET oncogene. The API has no regex support, so we can't require a
// word boundary server-side; instead we keep a record only when at least one
// occurrence of the gene is flanked by non-letters. Punctuation/space
// boundaries such as "(MET)", "MET exon 14" and "MET-amplified" still qualify,
// so true targeted-therapy labels (capmatinib, amivantamab, …) are retained.
function openFdaEscapeRegExp(s) {
    return s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
}
function openFdaGeneAppearsAsWord(text, gene) {
    if (!text || !gene) return false;
    return new RegExp(String.raw`(?<![A-Za-z])${openFdaEscapeRegExp(gene)}(?![A-Za-z])`).test(text);
}

// ── openFDA gene synonyms & false-positive exceptions ────────────────────
// By default openFDA matching is an "all-caps" filter: the queried gene is
// upper-cased (e.g. "KIT") and a record is kept only when that exact upper-case
// symbol appears as a whole word in indications_and_usage. That is deliberate —
// it stops lowercase English words ("kit", "met") and case-variant non-gene
// uses from matching.
//
// A few genes, though, are written in FDA labels under aliases that are NOT the
// all-caps symbol, so the all-caps filter wrongly drops the label we want. KIT
// is the motivating case: the Gleevec/imatinib label never says "KIT"; it says
// "Kit (CD117)-positive" and "c-Kit mutation". OPENFDA_GENE_SYNONYMS lets us add
// per-gene aliases that are matched case-SENSITIVELY *exactly as written* (so
// "c-Kit" matches "c-Kit", not "C-KIT"). This bypasses the all-caps rule for
// that one symbol while leaving the general filter intact for every other gene.
// (A bare "Kit" alias was tried but produced false positives and was removed —
// "Kit (CD117)" is still matched via the CD117 alias.)
//
// OPENFDA_FALSE_POSITIVE_PHRASES lists case-INSENSITIVE phrases that contain the
// gene's letters but are not the gene — e.g. "BOWEL PREP KIT" (a colonoscopy
// prep, not the KIT receptor). A record is dropped when every gene/synonym hit
// falls inside one of these phrases.
//
const OPENFDA_GENE_SYNONYMS = {
    KIT: ['c-Kit', 'CD117'],
};
const OPENFDA_FALSE_POSITIVE_PHRASES = {
    KIT: ['bowel prep kit'],
};

function openFdaSynonymsFor(gene) {
    return OPENFDA_GENE_SYNONYMS[gene] || [];
}

// All whole-word, case-sensitive match spans of `term` in `text`.
function openFdaWordSpans(text, term) {
    if (!text || !term) return [];
    const re = new RegExp(String.raw`(?<![A-Za-z])${openFdaEscapeRegExp(term)}(?![A-Za-z])`, 'g');
    const spans = [];
    let m;
    while ((m = re.exec(text)) !== null) {
        spans.push({ start: m.index, end: m.index + m[0].length });
        if (re.lastIndex === m.index) re.lastIndex++;
    }
    return spans;
}

// Case-insensitive match spans of each false-positive phrase.
function openFdaFalsePositiveSpans(text, phrases) {
    if (!text || !phrases || !phrases.length) return [];
    const spans = [];
    for (const p of phrases) {
        const re = new RegExp(openFdaEscapeRegExp(p), 'gi');
        let m;
        while ((m = re.exec(text)) !== null) {
            spans.push({ start: m.index, end: m.index + m[0].length });
            if (re.lastIndex === m.index) re.lastIndex++;
        }
    }
    return spans;
}

// Decide whether an FDA indications_and_usage string matches the queried gene.
// Returns '' to keep, or an exclusion reason: 'case' (neither the all-caps
// symbol nor any verbatim synonym is present), 'boundary' (present only inside a
// larger word), 'falsePositive' (present only inside a known false-positive
// phrase), or 'negation' (every symbol occurrence sits in a negation span).
// For genes with no synonyms and no false-positive phrases this reduces exactly
// to the original three-step filter.
function openFdaRecordExclusionReason(ind, gene) {
    if (!ind || !gene) return 'case';
    const synonyms = openFdaSynonymsFor(gene);
    const fpSpans = openFdaFalsePositiveSpans(ind, OPENFDA_FALSE_POSITIVE_PHRASES[gene] || []);
    const outsideFp = (s) => !fpSpans.some(f => s.start >= f.start && s.end <= f.end);

    // (1) case-sensitive presence of the all-caps symbol OR a verbatim synonym.
    if (!ind.includes(gene) && !synonyms.some(t => ind.includes(t))) return 'case';

    // Whole-word hits, dropping any that sit wholly inside a false-positive phrase.
    const geneSpans = openFdaWordSpans(ind, gene).filter(outsideFp);
    const synSpans = synonyms.flatMap(t => openFdaWordSpans(ind, t)).filter(outsideFp);

    // (2) no surviving whole-word hit → substring of a larger word, or only
    //     inside a false-positive phrase ("BOWEL PREP KIT").
    if (geneSpans.length === 0 && synSpans.length === 0) {
        const hadRawWord = openFdaGeneAppearsAsWord(ind, gene)
            || synonyms.some(t => openFdaGeneAppearsAsWord(ind, t));
        return (hadRawWord && fpSpans.length) ? 'falsePositive' : 'boundary';
    }

    // (3) negation — drop only when the all-caps symbol is the sole evidence and
    //     every one of its occurrences is negated. A positive synonym hit (e.g.
    //     "c-Kit mutation") rescues the record; FDA negation boilerplate is
    //     written with all-caps symbols, so synonyms aren't negation-checked.
    if (synSpans.length === 0 && openFdaGeneOnlyInNegativeContext(ind, gene)) return 'negation';
    return '';
}

async function fetchOpenFdaDrugLabels(gene) {
    if (!gene) return { total: 0, fetched: 0, excluded: 0, excludedCase: 0, excludedBoundary: 0, excludedFalsePositive: 0, excludedNegation: 0, results: [] };
    const LIMIT = 100;
    const MAX_RECORDS = 1000;
    // Restrict to prescription drugs server-side. The vast majority of false
    // positives (homeopathic remedies, OTC monographs whose ingredient names
    // contain the gene's letters) are HUMAN OTC DRUG / unapproved homeopathic
    // products, so this clause removes them before they consume our paging
    // budget — important when a gene like "MET" otherwise matches 600+ labels
    // and real targeted therapies could fall past the MAX_RECORDS cap. All FDA
    // targeted oncology therapies and biologics carry product_type
    // "HUMAN PRESCRIPTION DRUG", so this does not drop labels we want.
    const PRESCRIPTION_FILTER = '+AND+openfda.product_type:%22HUMAN+PRESCRIPTION+DRUG%22';
    const baseSearch = `indications_and_usage:%22${encodeURIComponent(gene)}%22${PRESCRIPTION_FILTER}`;

    const fetchPage = async (skip) => {
        const url = `https://api.fda.gov/drug/label.json?search=${baseSearch}&limit=${LIMIT}${skip ? `&skip=${skip}` : ''}`;
        const resp = await fetchWithTimeout(url, {}, API_TIMEOUT_MS.openFda);
        if (!resp.ok) {
            if (resp.status === 404) return null;
            throw new Error(`openFDA API error: ${resp.status}`);
        }
        return resp.json();
    };

    try {
        const firstData = await fetchPage(0);
        if (!firstData) return { total: 0, fetched: 0, excluded: 0, excludedCase: 0, excludedBoundary: 0, excludedFalsePositive: 0, excludedNegation: 0, results: [] };

        const total = firstData?.meta?.results?.total || 0;
        let raw = firstData?.results || [];

        if (total > LIMIT) {
            const pagesToFetch = Math.ceil(Math.min(total, MAX_RECORDS) / LIMIT);
            for (let page = 1; page < pagesToFetch; page++) {
                const data = await fetchPage(page * LIMIT);
                if (data?.results) raw = raw.concat(data.results);
            }
        }

        let excludedCase = 0;
        let excludedBoundary = 0;
        let excludedFalsePositive = 0;
        let excludedNegation = 0;
        const results = [];
        for (const item of raw) {
            const ind = item.indications_and_usage?.[0] || '';
            const reason = openFdaRecordExclusionReason(ind, gene);
            if (reason === 'case') { excludedCase++; continue; }
            if (reason === 'boundary') { excludedBoundary++; continue; }
            if (reason === 'falsePositive') { excludedFalsePositive++; continue; }
            if (reason === 'negation') { excludedNegation++; continue; }
            results.push({
                brand_name: item.openfda?.brand_name?.[0] || '',
                generic_name: item.openfda?.generic_name?.[0] || '',
                manufacturer: item.openfda?.manufacturer_name?.[0] || '',
                route: (item.openfda?.route || []).join(', '),
                application_number: item.openfda?.application_number?.[0] || '',
                indications_and_usage: ind,
                purpose: item.purpose?.[0] || '',
            });
        }
        return {
            total,
            fetched: raw.length,
            excluded: excludedCase + excludedBoundary + excludedFalsePositive + excludedNegation,
            excludedCase,
            excludedBoundary,
            excludedFalsePositive,
            excludedNegation,
            results,
        };
    } catch (e) {
        console.warn('openFDA fetch failed', e);
        throw e;
    }
}

// openFDA can return many label records for drug-rich genes — HER2/ERBB2 assembles
// ~957 KB, almost entirely openFDA — which risks Vercel's request ceiling and model
// context limits. Cap the number of records for the AI payload, but keep each record's
// full text: `indications_and_usage` is the crucial biomarker-approval section and must
// not be truncated. When records are dropped, add an explicit note so the model (and
// anyone reading the context inspector) knows the list was capped. Returns a NEW object
// so the on-screen openFDA card's data is left untouched.
function condenseOpenFdaForAi(data, { maxRecords = 40 } = {}) {
    if (!data || !Array.isArray(data.results)) return data;
    if (data.results.length <= maxRecords) return data;
    const results = data.results.slice(0, maxRecords);
    const omitted = data.results.length - results.length;
    return {
        ...data,
        results,
        openfda_records_truncated: {
            shown: results.length,
            total: data.results.length,
            omitted,
            note: `openFDA returned ${data.results.length} label records; only the first ${results.length} are included here to bound payload size. Full indications_and_usage text is retained for the included records.`
        }
    };
}

// A search and both AI actions can overlap. Keep a single request, including an
// empty successful result, and allow a failed request to be retried.
function reuseLookupRequest(requests, key, load) {
    if (!requests.has(key)) {
        requests.set(key, Promise.resolve().then(load).catch(error => {
            requests.delete(key);
            throw error;
        }));
    }
    return requests.get(key);
}

function clinvarCitationIndex(record) {
    const citations = new Map();
    for (const submission of record?.submissions ?? []) {
        const methodPmids = new Set(submission.citations.filter(c => c.scope === 'assertion_method').map(c => c.pmid));
        for (const citation of submission.citations) {
            const { pmid, scope, locations } = citation;
            if (scope !== 'variant_evidence' || methodPmids.has(pmid) || !/^[1-9]\d{0,8}$/.test(pmid)) continue;
            if (!citations.has(pmid)) citations.set(pmid, []);
            citations.get(pmid).push({ accession: scvAccession(submission), submitter: submission.submitter, locations });
        }
    }
    return citations;
}

async function combineClinvarPublications(record, search, loadPmids, isCurrentSearch) {
    const batchSize = 20; // /api/pubmed explicit PMID limit
    const maxLookups = batchSize * 2;
    const citations = clinvarCitationIndex(record);
    const searchArticles = new Map((search?.articles ?? []).map(article => [String(article.pmid), article]));
    const toLookUp = [...citations.keys()].filter(pmid => {
        const article = searchArticles.get(pmid);
        return !article?.title || !article.abstract || !article.journal || !article.year;
    });
    const pmids = toLookUp.slice(0, maxLookups);
    const requested = new Set(pmids);
    const omitted = new Set(toLookUp.slice(maxLookups));
    const fetched = new Map();
    // At most two bounded EFetch calls. Serialize batches to ease NCBI's rate limit.
    for (let offset = 0; offset < pmids.length && isCurrentSearch(); offset += batchSize) {
        const ids = pmids.slice(offset, offset + batchSize).sort();
        try {
            const data = await loadPmids(ids);
            for (const article of data.articles ?? []) {
                if (ids.includes(String(article.pmid))) fetched.set(String(article.pmid), article);
            }
        } catch (err) {
            console.warn('ClinVar-cited PubMed records unavailable', err);
        }
    }
    const additional = [];
    let missing = 0;
    for (const [pmid, provenance] of citations) {
        const existing = searchArticles.get(pmid);
        const found = fetched.get(pmid);
        const abstract = found?.abstract || existing?.abstract || '';
        const article = {
            pmid,
            title: found?.title || existing?.title || '',
            authors: found?.authors || existing?.authors || '',
            journal: found?.journal || existing?.journal || '',
            year: found?.year || existing?.year || '',
            abstract,
            clinvar_citations: provenance,
            abstract_status: abstract ? 'available' : found ? 'not_listed' : omitted.has(pmid) ? 'omitted' : 'unavailable'
        };
        if (requested.has(pmid) && !found) missing++;
        if (existing) searchArticles.set(pmid, article);
        else additional.push(article);
    }
    return {
        search: search && !search.error ? { ...search, articles: [...searchArticles.values()] } : search,
        cited: {
            citedPmidCount: citations.size,
            overlapWithSearchCount: citations.size - additional.length,
            pubmedLookupOmittedCount: omitted.size,
            pubmedLookupUnavailableCount: missing,
            articles: additional
        }
    };
}

function renderPubmedArticle(article, abstractOpen = false) {
    const entry = document.createElement('div');
    entry.className = 'pubmed-article';
    const label = article.title || `PMID ${article.pmid}`;
    if (/^[1-9]\d{0,8}$/.test(article.pmid)) appendEvidenceLink(entry, label, `https://pubmed.ncbi.nlm.nih.gov/${article.pmid}/`);
    else appendEvidenceText(entry, label);
    const meta = [article.authors, article.journal, article.year, article.title && article.pmid ? `PMID ${article.pmid}` : ''].filter(Boolean);
    if (meta.length) appendEvidenceText(entry, meta.join(' · '));
    if (article.clinvar_citations?.length) {
        const sources = article.clinvar_citations.map(c => c.accession || c.submitter || 'ClinVar submission');
        appendEvidenceText(entry, `Cited by ${[...new Set(sources)].join(', ')} in ClinVar`);
    }
    if (article.abstract) {
        const abstract = appendEvidenceDetails(entry, 'Abstract');
        abstract.open = abstractOpen;
        appendEvidenceText(abstract, article.abstract, 'evidence-comment');
    } else if (article.abstract_status === 'not_listed') {
        appendEvidenceText(entry, 'PubMed lists no abstract.');
    }
    return entry;
}

function appendClinvarPublications(parent, cited) {
    if (!cited?.citedPmidCount) return;
    const details = appendEvidenceDetails(parent, `ClinVar-cited publications (${cited.citedPmidCount})`);
    appendEvidenceText(details, 'The citations come from ClinVar submissions. Consult the papers for variant-specific results.');
    if (cited.overlapWithSearchCount) appendEvidenceText(details, `${cited.overlapWithSearchCount} also appear in the search results above.`);
    if (cited.pubmedLookupOmittedCount) appendEvidenceText(details, `PubMed metadata lookup limit reached for ${cited.pubmedLookupOmittedCount} cited PMIDs. Their citation links are available.`);
    if (cited.pubmedLookupUnavailableCount) appendEvidenceText(details, `PubMed records could not be retrieved for ${cited.pubmedLookupUnavailableCount} cited PMIDs. Their citation links are available.`);
    for (const article of cited.articles) details.appendChild(renderPubmedArticle(article));
}

// `variantQuery` ({ gene, variant, extra? }) switches the proxy to its
// LitVar2/PubTator3 path: variant-normalized literature (papers writing the
// same change as p.Val600Glu, c.1799T>A or an rsID all match), relevance-ranked.
// The proxy falls back to the plain `searchTerm` search when no variant entity
// matches, so passing both is always safe.
async function fetchPubmedArticles(searchTerm, limit = 5, variantQuery = null) {
    const hasVariant = variantQuery && String(variantQuery.variant || '').trim();
    if (!searchTerm && !hasVariant) return { total: 0, articles: [] };
    const params = new URLSearchParams({ limit: String(limit) });
    if (searchTerm) params.set('term', searchTerm);
    if (hasVariant) {
        if (variantQuery.gene) params.set('gene', variantQuery.gene);
        params.set('variant', variantQuery.variant);
        if (variantQuery.extra) params.set('extra', variantQuery.extra);
    }
    const data = await requestPubmed(params);
    return {
        total: data.total || 0, articles: data.articles || [], litvar: data.litvar || null, backend: data.backend || 'term',
        abstractsUnavailable: Boolean(data.abstractsUnavailable),
        notFound: Array.isArray(data.notFound) ? data.notFound.map(String) : []
    };
}

async function requestPubmed(params) {
    const endpoint = getConfiguredApiEndpoint('PUBMED_API_ENDPOINT', '/api/pubmed');
    const res = await fetchWithTimeout(appendQueryParams(endpoint, params), {}, API_TIMEOUT_MS.pubmed);
    if (!res.ok) throw new Error(`PubMed proxy error: ${res.status}`);
    const data = await res.json();
    if (data?.error) throw new Error(data.error);
    return data;
}

async function fetchClinicalTrials(gene, tumorType) {
    if (!gene) return { total: 0, studies: [] };
    const params = new URLSearchParams({ gene });
    if (tumorType) params.set('tumorType', tumorType);
    const endpoint = getConfiguredApiEndpoint('CLINICAL_TRIALS_API_ENDPOINT', '/api/clinicaltrials');
    try {
        const res = await fetchWithTimeout(appendQueryParams(endpoint, params), {}, API_TIMEOUT_MS.clinicalTrials);
        if (!res.ok) return { total: 0, studies: [] };
        const data = await res.json();
        if (data?.error) { console.warn('ClinicalTrials.gov proxy error:', data.error); return { total: 0, studies: [] }; }
        return { total: data.total || 0, studies: data.studies || [], searchTerm: data.searchTerm || gene };
    } catch (e) {
        console.warn('fetchClinicalTrials failed', e);
        return { total: 0, studies: [] };
    }
}

/*
 * ── Shared card builders ────────────────────────────────────────────────────
 *
 * The gene-only mode and the full variant mode render the same PubMed, FDA
 * drugs, Clinical Trials and Guidelines cards. These used to be two verbatim
 * copies (~800 lines) that drifted apart one forgotten edit at a time; each
 * card is now built once here and parameterised on the few things that differ
 * (tab labels, search terms, which extras/cache object to populate).
 */

// PubMed card. `tabs` is 1-3 entries of { label, term, extraKey, variantQuery? };
// with a single entry no tab bar is rendered. `variantQuery` ({ gene, variant,
// extra? }) routes that tab through the LitVar2 variant-normalized search, with
// the term search as fallback. Results are stashed under extras[extraKey] for
// the AI-review payload.
function createPubmedCard({ container, tabs, extras, loadSearch = fetchPubmedArticles, loadClinvarPublications = null,
    isCurrentSearch = () => true }) {
    const PUBMED_LIMIT = 5;
    const pmCard = document.createElement('div');
    pmCard.className = 'card';
    const pmTitle = document.createElement('h3');
    pmTitle.textContent = 'PubMed';
    applyCardTheme(pmCard, 'PubMed');
    pmCard.appendChild(pmTitle);
    const pmContent = document.createElement('div');
    pmContent.className = 'card-content';

    const buildPmResultsPanel = (panel, searchTerm, extraKey, variantQuery) => {
        const queryUrl = searchTerm
            ? `https://pubmed.ncbi.nlm.nih.gov/?term=${encodeURIComponent(searchTerm)}&sort=relevance`
            : 'https://pubmed.ncbi.nlm.nih.gov/';
        const linkEl = document.createElement('a');
        linkEl.href = queryUrl;
        linkEl.target = '_blank';
        linkEl.rel = 'noopener noreferrer';
        linkEl.textContent = 'Search PubMed ↗';
        panel.appendChild(linkEl);
        if (searchTerm) {
            const queryLabel = document.createElement('div');
            queryLabel.style.cssText = 'font-size:0.8rem;color:#6b7280;margin:2px 0 6px;';
            queryLabel.textContent = `Query: "${searchTerm}"`;
            panel.appendChild(queryLabel);
        }
        const resultsDiv = document.createElement('div');
        const articleNodes = new Map();
        if (searchTerm || variantQuery) {
            const spinner = document.createElement('div');
            spinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
            spinner.textContent = 'Loading PubMed results…';
            resultsDiv.appendChild(spinner);
        }
        panel.appendChild(resultsDiv);
        if (searchTerm || variantQuery) {
            loadSearch(searchTerm, PUBMED_LIMIT, variantQuery).then(data => {
                if (!isCurrentSearch()) return;
                const { total, articles, litvar, backend, notFound = [] } = data;
                extras[extraKey] = { query: searchTerm, ...data };
                resultsDiv.innerHTML = '';
                // Provenance line: which spelling-normalized entity matched. A
                // LitVar2 hit means every nomenclature form of the variant was
                // searched, not just the literal query text above.
                if (litvar && backend === 'litvar') {
                    const lvNote = document.createElement('div');
                    lvNote.style.cssText = 'font-size:0.78rem;color:#0369a1;margin-bottom:6px;';
                    lvNote.textContent = `Variant-matched via LitVar2: ${litvar.name}${litvar.rsid ? ` (${litvar.rsid})` : ''} — all nomenclature spellings, ranked by relevance`;
                    resultsDiv.appendChild(lvNote);
                }
                if (total === 0 || articles.length === 0) {
                    const noRes = document.createElement('div');
                    noRes.style.cssText = 'font-size:0.85rem;color:#6b7280;';
                    // A term PubMed has never indexed is why — say which, so a
                    // different spelling can be tried through the link above.
                    noRes.textContent = notFound.length
                        ? `No PubMed results found — no article in PubMed uses "${notFound.join('", "')}".`
                        : 'No PubMed results found.';
                    resultsDiv.appendChild(noRes);
                    return;
                }
                const countEl = document.createElement('div');
                countEl.style.cssText = 'font-size:0.85rem;font-weight:600;margin-bottom:6px;';
                countEl.textContent = total > PUBMED_LIMIT
                    ? `Showing ${articles.length} of ${total.toLocaleString()} results (most relevant)`
                    : `${articles.length} result${articles.length !== 1 ? 's' : ''}`;
                resultsDiv.appendChild(countEl);
                for (const art of articles) {
                    if (articleNodes.has(String(art.pmid))) continue;
                    const entry = renderPubmedArticle(art);
                    articleNodes.set(String(art.pmid), entry);
                    resultsDiv.appendChild(entry);
                }
                if (data.abstractsUnavailable) appendEvidenceText(resultsDiv, 'PubMed abstracts could not be retrieved.');
                if (total > PUBMED_LIMIT) {
                    const seeAll = document.createElement('a');
                    seeAll.href = (litvar && litvar.url) ? litvar.url : queryUrl;
                    seeAll.target = '_blank';
                    seeAll.rel = 'noopener noreferrer';
                    seeAll.style.fontSize = '0.82rem';
                    seeAll.textContent = (litvar && litvar.url)
                        ? `See all ${total.toLocaleString()} variant-matched articles on LitVar2 ↗`
                        : `See all ${total.toLocaleString()} results on PubMed ↗`;
                    resultsDiv.appendChild(seeAll);
                }
            }).catch(() => {
                if (isCurrentSearch()) resultsDiv.textContent = 'PubMed unavailable.';
            });
        }
        if (loadClinvarPublications && extraKey === 'pubmed') {
            loadClinvarPublications().then(({ search, cited }) => {
                if (!isCurrentSearch()) return;
                for (const article of search?.articles ?? []) {
                    const current = articleNodes.get(article.pmid);
                    if (current && article.clinvar_citations?.length) {
                        current.replaceWith(renderPubmedArticle(article, current.querySelector('details')?.open));
                    }
                }
                appendClinvarPublications(panel, cited);
            }).catch(err => console.warn('ClinVar citation details unavailable', err));
        }
    };

    if (tabs.length > 1) {
        const tabBar = document.createElement('div');
        tabBar.className = 'card-tabs';
        const tabBtns = [];
        const tabPanels = [];
        const activateTab = (idx) => {
            tabBtns.forEach((b, i) => b.classList.toggle('active', i === idx));
            tabPanels.forEach((p, i) => p.classList.toggle('active', i === idx));
        };
        tabs.forEach((tab, i) => {
            const btn = document.createElement('button');
            btn.type = 'button';
            btn.className = i === 0 ? 'card-tab-btn active' : 'card-tab-btn';
            btn.textContent = tab.label;
            btn.addEventListener('click', () => activateTab(i));
            tabBar.appendChild(btn);
            tabBtns.push(btn);
            const panel = document.createElement('div');
            panel.className = i === 0 ? 'card-tab-panel active' : 'card-tab-panel';
            tabPanels.push(panel);
        });
        pmContent.appendChild(tabBar);
        tabs.forEach((tab, i) => {
            buildPmResultsPanel(tabPanels[i], tab.term, tab.extraKey, tab.variantQuery || null);
            pmContent.appendChild(tabPanels[i]);
        });
    } else {
        buildPmResultsPanel(pmContent, tabs[0].term, tabs[0].extraKey, tabs[0].variantQuery || null);
    }

    pmCard.appendChild(pmContent);
    if (container) container.appendChild(pmCard);
    return pmCard;
}

// FDA-Approved Drugs card: Companion Dx / openFDA Labels / BBKB tabs.
// Companion-Dx records land in cardCache.fda_companion_diagnostics_records and
// the openFDA payload in extras.openfda so the AI-review buildContext can reuse
// them instead of re-fetching.
function createFdaDrugsCard({ container, gene, extras, cardCache }) {
    const fdaCard = document.createElement('div');
    fdaCard.className = 'card';
    const fdaTitle = document.createElement('h3');
    fdaTitle.textContent = 'FDA-Approved Drugs (by gene)';
    applyCardTheme(fdaCard, 'FDA-Approved Drugs (by gene)');
    fdaCard.appendChild(fdaTitle);
    const fdaContent = document.createElement('div');
    fdaContent.className = 'card-content';

    if (!gene) {
        const noGeneEl = document.createElement('div');
        noGeneEl.style.cssText = 'font-size:0.85rem;color:#6b7280;';
        noGeneEl.textContent = 'No gene identified for FDA drug lookup.';
        fdaContent.appendChild(noGeneEl);
        fdaCard.appendChild(fdaContent);
        if (container) container.appendChild(fdaCard);
        return fdaCard;
    }

    // Tab bar
    const fdaTabBar = document.createElement('div');
    fdaTabBar.className = 'card-tabs';
    const fdaTabLabels = ['Companion Dx', 'openFDA Labels', 'BBKB', 'DGIdb'];
    const fdaTabBtns = [];
    const fdaTabPanels = [];
    const activateFdaTab = (idx) => {
        fdaTabBtns.forEach((b, i) => b.classList.toggle('active', i === idx));
        fdaTabPanels.forEach((p, i) => p.classList.toggle('active', i === idx));
    };
    fdaTabLabels.forEach((label, i) => {
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = i === 0 ? 'card-tab-btn active' : 'card-tab-btn';
        btn.textContent = label;
        btn.addEventListener('click', () => activateFdaTab(i));
        fdaTabBar.appendChild(btn);
        fdaTabBtns.push(btn);
        const panel = document.createElement('div');
        panel.className = i === 0 ? 'card-tab-panel active' : 'card-tab-panel';
        fdaTabPanels.push(panel);
    });
    fdaContent.appendChild(fdaTabBar);
    const [compDxPanel, openFdaPanel, bbkbPanel, dgidbPanel] = fdaTabPanels;

    fdaTabPanels.forEach((p) => fdaContent.appendChild(p));
    fdaCard.appendChild(fdaContent);
    if (container) container.appendChild(fdaCard);

    // --- DGIdb panel ---
    renderDgidbPanel(dgidbPanel, gene, extras);

    // --- Companion Dx panel ---
    const fdaCompDxUrl = 'https://www.fda.gov/medical-devices/in-vitro-diagnostics/list-cleared-or-approved-companion-diagnostic-devices-in-vitro-and-imaging-tools';
    const fdaLinkEl = document.createElement('a');
    fdaLinkEl.href = fdaCompDxUrl;
    fdaLinkEl.target = '_blank';
    fdaLinkEl.rel = 'noopener noreferrer';
    fdaLinkEl.textContent = 'FDA companion diagnostics list ↗';
    compDxPanel.appendChild(fdaLinkEl);

    const fdaQueryLabel = document.createElement('div');
    fdaQueryLabel.style.cssText = 'font-size:0.8rem;color:#6b7280;margin:2px 0 2px;';
    fdaQueryLabel.textContent = `Gene: ${gene}`;
    compDxPanel.appendChild(fdaQueryLabel);

    const fdaDisclaimer = document.createElement('div');
    fdaDisclaimer.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin:0 0 6px;font-style:italic;';
    fdaDisclaimer.textContent = 'Note: FDA list does not always note resistance mutations.';
    compDxPanel.appendChild(fdaDisclaimer);

    const fdaResultsDiv = document.createElement('div');
    const fdaSpinner = document.createElement('div');
    fdaSpinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
    fdaSpinner.textContent = 'Loading FDA drug data…';
    fdaResultsDiv.appendChild(fdaSpinner);
    compDxPanel.appendChild(fdaResultsDiv);

    fetchFdaCompanionDiagnostics(gene).then((records) => {
        if (cardCache) cardCache.fda_companion_diagnostics_records = records;
        fdaResultsDiv.innerHTML = '';
        if (!records || records.length === 0) {
            const noResults = document.createElement('div');
            noResults.style.cssText = 'font-size:0.85rem;color:#6b7280;';
            noResults.textContent = `No FDA companion diagnostic records found for ${gene}.`;
            fdaResultsDiv.appendChild(noResults);
            return;
        }
        const countEl = document.createElement('div');
        countEl.style.cssText = 'font-size:0.85rem;font-weight:600;margin-bottom:6px;';
        countEl.textContent = `${records.length} record${records.length !== 1 ? 's' : ''}`;
        fdaResultsDiv.appendChild(countEl);

        const table = document.createElement('table');
        table.style.cssText = 'width:100%;border-collapse:collapse;font-size:0.82rem;';
        const thead = document.createElement('thead');
        const headerRow = document.createElement('tr');
        ['Drug', 'Disease', 'Biomarker detail'].forEach((col) => {
            const th = document.createElement('th');
            th.style.cssText = 'text-align:left;padding:4px 6px;border-bottom:2px solid #fca5a5;background:#fff7f7;color:#7f1d1d;font-weight:600;';
            th.textContent = col;
            headerRow.appendChild(th);
        });
        thead.appendChild(headerRow);
        table.appendChild(thead);

        const FDA_PREVIEW_ROWS = 5;
        const buildRow = (rec, i) => {
            const tr = document.createElement('tr');
            tr.style.background = i % 2 === 0 ? '#fff' : '#fff7f7';
            const cellStyle = 'padding:4px 6px;vertical-align:top;border-bottom:1px solid #fee2e2;';
            const tdDrug = document.createElement('td');
            tdDrug.style.cssText = cellStyle + 'font-weight:600;';
            const drugsArr = Array.isArray(rec.therapy?.drugs) ? rec.therapy.drugs : [];
            tdDrug.textContent = drugsArr.length
                ? drugsArr.map(d => d.trade_name ? `${d.trade_name} (${d.generic_name})` : d.generic_name || d.raw || '').filter(Boolean).join(', ')
                : (rec.therapy?.raw || '—');
            const tdDisease = document.createElement('td');
            tdDisease.style.cssText = cellStyle + 'color:#374151;';
            const rawDisease = rec.indication?.raw || rec.indication?.disease || '—';
            tdDisease.textContent = rec.indication?.disease
                || rawDisease.replace(/\s*[-–]\s*(Tissue|Plasma|Blood|Serum|Urine|FFPE|Fresh Frozen|Whole Blood|ctDNA)\s*$/i, '').trim()
                || rawDisease;
            const tdDetail = document.createElement('td');
            tdDetail.style.cssText = cellStyle + 'color:#374151;';
            tdDetail.textContent = rec.biomarker?.details || rec.biomarker?.name || '—';
            tr.appendChild(tdDrug);
            tr.appendChild(tdDisease);
            tr.appendChild(tdDetail);
            return tr;
        };

        const tbody = document.createElement('tbody');
        records.slice(0, FDA_PREVIEW_ROWS).forEach((rec, i) => tbody.appendChild(buildRow(rec, i)));
        table.appendChild(tbody);
        fdaResultsDiv.appendChild(table);

        if (records.length > FDA_PREVIEW_ROWS) {
            const details = document.createElement('details');
            details.style.cssText = 'margin-top:2px;';
            const summary = document.createElement('summary');
            summary.style.cssText = 'font-size:0.82rem;color:#7f1d1d;cursor:pointer;padding:4px 2px;list-style:revert;';
            summary.textContent = `Show ${records.length - FDA_PREVIEW_ROWS} more…`;
            details.appendChild(summary);
            const extraTable = document.createElement('table');
            extraTable.style.cssText = 'width:100%;border-collapse:collapse;font-size:0.82rem;';
            const extraTbody = document.createElement('tbody');
            records.slice(FDA_PREVIEW_ROWS).forEach((rec, i) => extraTbody.appendChild(buildRow(rec, FDA_PREVIEW_ROWS + i)));
            extraTable.appendChild(extraTbody);
            details.appendChild(extraTable);
            fdaResultsDiv.appendChild(details);
        }

        const note = document.createElement('div');
        note.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
        note.textContent = 'Source: FDA companion diagnostics list. Verify against current FDA labeling before clinical use.';
        fdaResultsDiv.appendChild(note);
    }).catch(() => {
        fdaResultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">FDA drug data unavailable.</div>';
    });

    // --- BBKB panel ---
    renderBbkbBiomarkerTherapies(bbkbPanel, gene, extras);

    // --- openFDA Labels panel ---
    const ofLinkEl = document.createElement('a');
    ofLinkEl.href = 'https://open.fda.gov/apis/drug/label/';
    ofLinkEl.target = '_blank';
    ofLinkEl.rel = 'noopener noreferrer';
    ofLinkEl.textContent = 'openFDA drug label database ↗';
    openFdaPanel.appendChild(ofLinkEl);

    const ofQueryLabel = document.createElement('div');
    ofQueryLabel.style.cssText = 'font-size:0.8rem;color:#6b7280;margin:2px 0 6px;';
    ofQueryLabel.textContent = `Searching indications_and_usage for: "${gene}"`;
    openFdaPanel.appendChild(ofQueryLabel);

    const ofResultsDiv = document.createElement('div');
    const ofSpinner = document.createElement('div');
    ofSpinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
    ofSpinner.textContent = 'Loading openFDA results…';
    ofResultsDiv.appendChild(ofSpinner);
    openFdaPanel.appendChild(ofResultsDiv);

    fetchOpenFdaDrugLabels(gene).then(({ total, fetched, excluded, excludedCase, excludedBoundary, excludedFalsePositive, excludedNegation, results: ofResults }) => {
        extras.openfda = { gene, total, fetched, excluded, excludedCase, excludedBoundary, excludedFalsePositive, excludedNegation, results: ofResults };
        ofResultsDiv.innerHTML = '';
        if (!ofResults || ofResults.length === 0) {
            ofResultsDiv.innerHTML = `<div style="font-size:0.85rem;color:#6b7280;">No openFDA drug label results found for ${escapeHtml(gene)}.</div>`;
            return;
        }
        const OF_PREVIEW = 7;
        const ofCountEl = document.createElement('div');
        ofCountEl.style.cssText = 'font-size:0.85rem;font-weight:600;margin-bottom:8px;';
        const shownOf = `${Math.min(ofResults.length, OF_PREVIEW)} of ${ofResults.length} result${ofResults.length !== 1 ? 's' : ''}`;
        const excludedReasons = [];
        if (excludedCase) excludedReasons.push(`${excludedCase} case mismatch`);
        if (excludedBoundary) excludedReasons.push(`${excludedBoundary} substring of larger word`);
        if (excludedFalsePositive) excludedReasons.push(`${excludedFalsePositive} false-positive phrase`);
        if (excludedNegation) excludedReasons.push(`${excludedNegation} negated mention`);
        const excludedNote = excludedReasons.length ? ` (excluded: ${excludedReasons.join(', ')})` : '';
        ofCountEl.textContent = shownOf + excludedNote;
        ofResultsDiv.appendChild(ofCountEl);

        const buildDrugEl = (item) => {
            const drugEl = document.createElement('div');
            drugEl.style.cssText = 'margin-bottom:8px;padding:8px;background:#fff7f7;border:1px solid #fee2e2;border-radius:4px;font-size:0.82rem;';
            const nameEl = document.createElement('div');
            nameEl.style.cssText = 'font-weight:700;color:#7f1d1d;margin-bottom:2px;';
            const brandPart = item.brand_name ? item.brand_name : '';
            const genericPart = item.generic_name ? (brandPart ? `(${item.generic_name})` : item.generic_name) : '';
            nameEl.textContent = [brandPart, genericPart].filter(Boolean).join(' ') || 'Unknown drug';
            drugEl.appendChild(nameEl);
            const metaParts = [item.manufacturer, item.route].filter(Boolean);
            if (metaParts.length) {
                const metaEl = document.createElement('div');
                metaEl.style.cssText = 'color:#6b7280;margin-bottom:4px;';
                metaEl.textContent = metaParts.join(' · ');
                drugEl.appendChild(metaEl);
            }
            if (item.indications_and_usage) {
                const indDetails = document.createElement('details');
                indDetails.style.cssText = 'margin-top:2px;';
                const indSummary = document.createElement('summary');
                indSummary.style.cssText = 'cursor:pointer;color:#991b1b;font-weight:600;font-size:0.8rem;list-style:revert;padding:2px 0;';
                indSummary.textContent = 'Indications & Usage';
                indDetails.appendChild(indSummary);
                const indText = document.createElement('div');
                indText.style.cssText = 'margin-top:4px;color:#374151;line-height:1.5;white-space:pre-wrap;font-size:0.79rem;max-height:300px;overflow-y:auto;';
                indText.textContent = item.indications_and_usage;
                indDetails.appendChild(indText);
                drugEl.appendChild(indDetails);
            }
            return drugEl;
        };

        ofResults.slice(0, OF_PREVIEW).forEach((item) => ofResultsDiv.appendChild(buildDrugEl(item)));
        if (ofResults.length > OF_PREVIEW) {
            const ofMoreDetails = document.createElement('details');
            ofMoreDetails.style.cssText = 'margin-top:2px;';
            const ofMoreSummary = document.createElement('summary');
            ofMoreSummary.style.cssText = 'font-size:0.82rem;color:#7f1d1d;cursor:pointer;padding:4px 2px;list-style:revert;';
            ofMoreSummary.textContent = `Show ${ofResults.length - OF_PREVIEW} more…`;
            ofMoreDetails.appendChild(ofMoreSummary);
            ofResults.slice(OF_PREVIEW).forEach((item) => ofMoreDetails.appendChild(buildDrugEl(item)));
            ofResultsDiv.appendChild(ofMoreDetails);
        }
        const ofNote = document.createElement('div');
        ofNote.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
        ofNote.textContent = 'Source: openFDA drug label API. Results show labels mentioning this gene in indications. Verify against current FDA labeling.';
        ofResultsDiv.appendChild(ofNote);
    }).catch(() => {
        ofResultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">openFDA data unavailable.</div>';
    });

    return fdaCard;
}

// Clinical Trials card. When `gene` is empty only the search link renders
// (matching the variant mode's no-gene behaviour). Fetched studies are stashed
// in cardCache.clinical_trials for the AI-review buildContext.
function createClinicalTrialsCard({ container, gene, tumorType, cardCache }) {
    const CT_PREVIEW = 5;
    const ctCard = document.createElement('div');
    ctCard.className = 'card';
    const ctTitle = document.createElement('h3');
    ctTitle.textContent = 'Clinical Trials';
    applyCardTheme(ctCard, 'Clinical Trials');
    ctCard.appendChild(ctTitle);
    const ctContent = document.createElement('div');
    ctContent.className = 'card-content';

    const ctBaseUrl = gene
        ? `https://clinicaltrials.gov/search?query=${encodeURIComponent([gene, tumorType].filter(Boolean).join(' '))}&recrs=b&type=Intr`
        : 'https://clinicaltrials.gov/';

    const ctLinkEl = document.createElement('a');
    ctLinkEl.href = ctBaseUrl;
    ctLinkEl.target = '_blank';
    ctLinkEl.rel = 'noopener noreferrer';
    ctLinkEl.textContent = 'Search ClinicalTrials.gov ↗';
    ctContent.appendChild(ctLinkEl);

    if (gene) {
        const ctQueryLabel = document.createElement('div');
        ctQueryLabel.style.cssText = 'font-size:0.8rem;color:#6b7280;margin:2px 0 6px;';
        const queryParts = [gene, tumorType].filter(Boolean);
        ctQueryLabel.textContent = `Query: "${queryParts.join(' + ')}" · Interventional · Recruiting · Phase 2+ · US`;
        ctContent.appendChild(ctQueryLabel);
    }

    const ctResultsDiv = document.createElement('div');
    if (gene) {
        const ctSpinner = document.createElement('div');
        ctSpinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
        ctSpinner.textContent = 'Loading clinical trials…';
        ctResultsDiv.appendChild(ctSpinner);
    }
    ctContent.appendChild(ctResultsDiv);
    ctCard.appendChild(ctContent);
    if (container) container.appendChild(ctCard);

    if (gene) {
        fetchClinicalTrials(gene, tumorType).then(({ total, studies }) => {
            if (cardCache) cardCache.clinical_trials = { total, studies };
            ctResultsDiv.innerHTML = '';
            if (total === 0 || studies.length === 0) {
                ctResultsDiv.innerHTML = '<div style="font-size:0.85rem;color:#6b7280;">No recruiting Phase 2+ interventional trials found in the US.</div>';
                return;
            }
            const countEl = document.createElement('div');
            countEl.style.cssText = 'font-size:0.85rem;font-weight:600;margin-bottom:8px;';
            countEl.textContent = `${total} recruiting trial${total !== 1 ? 's' : ''} found`;
            ctResultsDiv.appendChild(countEl);

            const buildTrialEl = (trial) => {
                const el = document.createElement('div');
                el.style.cssText = 'margin-bottom:10px;padding-bottom:10px;border-bottom:1px solid #ccfbf1;font-size:0.82rem;';
                const titleLine = document.createElement('div');
                if (trial.url) {
                    const link = document.createElement('a');
                    link.href = trial.url;
                    link.target = '_blank';
                    link.rel = 'noopener noreferrer';
                    link.style.fontWeight = '600';
                    link.textContent = trial.title || trial.nctId;
                    titleLine.appendChild(link);
                } else {
                    titleLine.style.fontWeight = '600';
                    titleLine.textContent = trial.title || trial.nctId;
                }
                el.appendChild(titleLine);
                const meta = document.createElement('div');
                meta.style.cssText = 'color:#6b7280;margin-top:3px;';
                const phaseParts = Array.isArray(trial.phases) && trial.phases.length
                    ? trial.phases.map(p => String(p).replace('PHASE', 'Phase ')).join('/')
                    : 'Phase N/A';
                const drugNames = (trial.interventions || [])
                    .filter(i => i.type === 'DRUG' || i.type === 'BIOLOGICAL' || i.type === 'COMBINATION_PRODUCT')
                    .map(i => i.name)
                    .filter(Boolean)
                    .slice(0, 4);
                const metaParts = [
                    trial.nctId,
                    phaseParts,
                    drugNames.length ? drugNames.join(', ') : null,
                    trial.usLocationCount ? `${trial.usLocationCount} US site${trial.usLocationCount !== 1 ? 's' : ''}` : null
                ].filter(Boolean);
                meta.textContent = metaParts.join(' · ');
                el.appendChild(meta);
                const hasExpandable = trial.briefSummary || (trial.conditions && trial.conditions.length > 0) || trial.inclusionCriteria;
                if (hasExpandable) {
                    const trialDetails = document.createElement('details');
                    trialDetails.style.cssText = 'margin-top:5px;';
                    const trialDetailsSummary = document.createElement('summary');
                    trialDetailsSummary.style.cssText = 'font-size:0.80rem;color:#0f766e;cursor:pointer;padding:2px 0;list-style:revert;';
                    trialDetailsSummary.textContent = 'Summary, conditions & eligibility';
                    trialDetails.appendChild(trialDetailsSummary);
                    const expandContent = document.createElement('div');
                    expandContent.style.cssText = 'font-size:0.80rem;color:#374151;margin-top:4px;line-height:1.5;padding:6px;background:#f0fdfa;border-radius:4px;';
                    if (trial.conditions && trial.conditions.length > 0) {
                        const condLabel = document.createElement('div');
                        condLabel.style.cssText = 'font-weight:600;margin-bottom:2px;';
                        condLabel.textContent = 'Conditions:';
                        expandContent.appendChild(condLabel);
                        const condVal = document.createElement('div');
                        condVal.style.cssText = 'margin-bottom:6px;';
                        condVal.textContent = trial.conditions.join(', ');
                        expandContent.appendChild(condVal);
                    }
                    if (trial.briefSummary) {
                        const summLabel = document.createElement('div');
                        summLabel.style.cssText = 'font-weight:600;margin-bottom:2px;';
                        summLabel.textContent = 'Summary:';
                        expandContent.appendChild(summLabel);
                        const summVal = document.createElement('div');
                        summVal.style.cssText = 'margin-bottom:6px;';
                        summVal.textContent = trial.briefSummary;
                        expandContent.appendChild(summVal);
                    }
                    if (trial.inclusionCriteria) {
                        const inclLabel = document.createElement('div');
                        inclLabel.style.cssText = 'font-weight:600;margin-bottom:2px;';
                        inclLabel.textContent = 'Inclusion Criteria:';
                        expandContent.appendChild(inclLabel);
                        const inclVal = document.createElement('pre');
                        inclVal.style.cssText = 'white-space:pre-wrap;font-family:inherit;margin:0;';
                        inclVal.textContent = trial.inclusionCriteria;
                        expandContent.appendChild(inclVal);
                    }
                    trialDetails.appendChild(expandContent);
                    el.appendChild(trialDetails);
                }
                return el;
            };

            studies.slice(0, CT_PREVIEW).forEach(trial => ctResultsDiv.appendChild(buildTrialEl(trial)));
            if (studies.length > CT_PREVIEW) {
                const moreDetails = document.createElement('details');
                moreDetails.style.cssText = 'margin-top:4px;';
                const moreSummary = document.createElement('summary');
                moreSummary.style.cssText = 'font-size:0.82rem;color:#0f766e;cursor:pointer;padding:4px 2px;list-style:revert;';
                moreSummary.textContent = `Show ${studies.length - CT_PREVIEW} more…`;
                moreDetails.appendChild(moreSummary);
                studies.slice(CT_PREVIEW).forEach(trial => moreDetails.appendChild(buildTrialEl(trial)));
                ctResultsDiv.appendChild(moreDetails);
            }
            const ctNote = document.createElement('div');
            ctNote.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
            ctNote.textContent = 'Source: ClinicalTrials.gov. Eligibility criteria not evaluated — verify before clinical use.';
            ctResultsDiv.appendChild(ctNote);
        }).catch(() => {
            ctResultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">Clinical trials data unavailable.</div>';
        });
    }

    return ctCard;
}

/*
 * ── Cancer Prevalence card (cBioPortal) ─────────────────────────────────────
 *
 * Answered from cBioPortal's public API (CORS-open — called directly from the
 * browser, no serverless function spent). The card asks two questions, and
 * they need different data:
 *
 *   "How common is it?"  One large pan-cancer cohort, MSK-IMPACT 50K (54,331
 *   tumors sequenced at one institution; Bandlamudi et al., Cancer Cell 2026),
 *   which is published and does not grow — hence the hard-coded sizes — and
 *   is named as the source of every percentage. It replaced MSK-IMPACT 2017
 *   (10,945 tumors), most of which it also holds.
 *
 *   "Has it been seen at all, and where?"  Every study cBioPortal holds
 *   mutation data for (searchCbioportalAllStudies). One cohort cannot answer
 *   this: VHL G93R is in none of either MSK-IMPACT cohort's tumors and in two
 *   of the China Pan-cancer study's, and the card used to say only "not seen
 *   in this cohort".
 */
const CBIOPORTAL_API = 'https://www.cbioportal.org/api';
const CBIOPORTAL_STUDY = {
    id: 'msk_impact_50k_2026',
    name: 'MSK-IMPACT 50K',
    citation: 'Bandlamudi et al., Cancer Cell 2026',
    sampleListId: 'msk_impact_50k_2026_all',
    profileId: 'msk_impact_50k_2026_mutations',
    totalSamples: 54331, // allSampleCount of the published study
    // The assay grew while the cohort was being sequenced: how many of its
    // tumors went through each version of the panel (the study's GENE_PANEL
    // attribute). A gene added in a later version was not looked at in the
    // earlier tumors, and they do not belong in its denominator — for a third
    // of the panel's genes that is not all 54,331, and for 37 of them it is
    // 7,817 (cbioportalProfiledSamples).
    panels: { IMPACT341: 2599, IMPACT410: 9366, IMPACT468: 34549, IMPACT505: 7817 },
    url: 'https://www.cbioportal.org/study/summary?id=msk_impact_50k_2026'
};

/*
 * The API has no filter by protein change, so the all-studies search fetches
 * every mutation of the gene and reads them here. A row is about 0.7 kB of
 * JSON: 3 MB for VHL (4,650 rows in 550 studies, December 2026) and over
 * 100 MB for TP53 (150,926 rows). So the rows are counted first — one request,
 * answered in a header — and fetched in as many requests as keep each near
 * `rowsPerRequest`. Each answer is tallied and dropped before the next is
 * read, so what is held at once stays small whatever the gene.
 */
const CBIOPORTAL_ALL_STUDIES = {
    rowsPerRequest: 20000,
    maxRequests: 12,
    concurrency: 3,
    cancerTypeCap: 1000,
    studiesShown: 5,
    changesShown: 8
};

// The cBioPortal page that shows a gene's alterations in one study.
function cbioportalGeneInStudyUrl(studyId, gene) {
    return `https://www.cbioportal.org/results?cancer_study_list=${encodeURIComponent(studyId)}&gene_list=${encodeURIComponent(gene)}`;
}

async function fetchCbioportalEntrezId(gene) {
    const geneRes = await fetchWithTimeout(
        `${CBIOPORTAL_API}/genes/${encodeURIComponent(gene)}`,
        { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.cbioportal);
    if (!geneRes.ok) return null; // unknown symbol → no card data
    const geneData = await geneRes.json();
    const entrez = Number(geneData && geneData.entrezGeneId);
    return Number.isInteger(entrez) && entrez > 0 ? entrez : null;
}

// Every mutation of the gene in the prevalence cohort. Asked twice if need
// be: the search of every study reads these rows too (see createCbioportalCard).
async function fetchCbioportalCohortMutations(entrez) {
    const mutRes = await fetchWithRetry(
        `${CBIOPORTAL_API}/molecular-profiles/${CBIOPORTAL_STUDY.profileId}/mutations/fetch?projection=SUMMARY`,
        {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
            body: JSON.stringify({ sampleListId: CBIOPORTAL_STUDY.sampleListId, entrezGeneIds: [entrez] })
        }, API_TIMEOUT_MS.cbioportal, { attempts: 2 });
    if (!mutRes.ok) throw new Error(`cBioPortal mutations fetch failed (${mutRes.status})`);
    const mutations = await mutRes.json();
    return Array.isArray(mutations) ? mutations : [];
}

// Resolve CANCER_TYPE for a set of samples, each { sampleId, studyId }. Capped
// so a very common variant cannot post a giant identifier list; callers note
// when capped. Resolves a Map of sample ID → cancer type.
async function fetchCbioportalCancerTypes(samples, cap = CBIOPORTAL_ALL_STUDIES.cancerTypeCap) {
    const asked = samples.slice(0, cap);
    const typeBySample = new Map();
    if (asked.length === 0) return typeBySample;
    const res = await fetchWithTimeout(
        `${CBIOPORTAL_API}/clinical-data/fetch?clinicalDataType=SAMPLE&projection=SUMMARY`,
        {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
            body: JSON.stringify({
                attributeIds: ['CANCER_TYPE'],
                identifiers: asked.map(({ sampleId, studyId }) => ({ entityId: sampleId, studyId }))
            })
        }, API_TIMEOUT_MS.cbioportal);
    if (!res.ok) throw new Error(`cBioPortal clinical-data fetch failed (${res.status})`);
    const rows = await res.json();
    (Array.isArray(rows) ? rows : []).forEach((r) => {
        if (r && r.sampleId && r.value) typeBySample.set(r.sampleId, r.value);
    });
    return typeBySample;
}

// [cancer type, samples] pairs, most samples first. Counts only the samples
// asked about, whatever the response holds.
function countCbioportalCancerTypes(typeBySample, samples) {
    const counts = new Map();
    samples.forEach(({ sampleId }) => {
        const type = typeBySample.get(sampleId);
        if (type) counts.set(type, (counts.get(type) || 0) + 1);
    });
    return [...counts.entries()].sort((a, b) => b[1] - a[1]);
}

// At most `cap` of a list's items, taken at even steps through it. A hotspot's
// carriers are too many to ask the tumor type of each (BRAF V600E: 4,094), and
// the first thousand of a list in order of sample ID are the studies whose IDs
// sort first, not a fair thousand.
function evenlySpaced(items, cap) {
    if (items.length <= cap) return items;
    return Array.from({ length: cap }, (_, i) => items[Math.floor((i * items.length) / cap)]);
}

// Which studies have mutation data, what each is called and how many of its
// samples were sequenced, from the API's two lists:
//   { profiles: [{ id, studyId }], studies: Map(studyId → { name, samples }) }
function cbioportalCatalogFrom(profiles, studies) {
    const byId = new Map();
    (Array.isArray(studies) ? studies : []).forEach((s) => {
        if (!s || !s.studyId) return;
        byId.set(s.studyId, {
            name: String(s.name || s.studyId),
            samples: Number(s.sequencedSampleCount) || Number(s.allSampleCount) || 0
        });
    });
    return {
        profiles: (Array.isArray(profiles) ? profiles : [])
            .filter((p) => p && p.molecularAlterationType === 'MUTATION_EXTENDED' && p.molecularProfileId && p.studyId)
            .map((p) => ({ id: p.molecularProfileId, studyId: p.studyId })),
        studies: byId
    };
}

// For a request whose answer is the same for every lookup: `ask` is made once
// a page. A failure is not kept — the next lookup asks again.
function askedOncePerPage(ask) {
    let request = null;
    return () => {
        if (!request) {
            const made = ask();
            request = made;
            made.catch(() => {
                if (request === made) request = null;
            });
        }
        return request;
    };
}

const fetchCbioportalCatalog = askedOncePerPage(async () => {
    const list = async (path) => {
        const res = await fetchWithTimeout(`${CBIOPORTAL_API}/${path}`,
            { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.cbioportal);
        if (!res.ok) throw new Error(`cBioPortal ${path.split('?')[0]} fetch failed (${res.status})`);
        return res.json();
    };
    const [profiles, studies] = await Promise.all([list('molecular-profiles?projection=SUMMARY'), list('studies?projection=DETAILED')]);
    return cbioportalCatalogFrom(profiles, studies);
});

// Which genes each version of the cohort's panel sequences, from the API's
// gene-panel records: Map(panel ID → Set of Entrez IDs).
function cbioportalPanelGenesFrom(panels) {
    const genes = new Map();
    (Array.isArray(panels) ? panels : []).forEach((panel) => {
        if (!panel || !panel.genePanelId || !Array.isArray(panel.genes)) return;
        genes.set(panel.genePanelId, new Set(panel.genes.map((g) => Number(g && g.entrezGeneId))));
    });
    return genes;
}

const fetchCbioportalPanelGenes = askedOncePerPage(async () => {
    const res = await fetchWithTimeout(`${CBIOPORTAL_API}/gene-panels/fetch?projection=DETAILED`,
        {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
            body: JSON.stringify(Object.keys(CBIOPORTAL_STUDY.panels))
        }, API_TIMEOUT_MS.cbioportal);
    if (!res.ok) throw new Error(`cBioPortal gene-panels fetch failed (${res.status})`);
    return cbioportalPanelGenesFrom(await res.json());
});

// How many of the cohort's tumors were sequenced for a gene: those that went
// through a version of the panel that has it. 0 for a gene on none of them;
// null where a version's gene list is missing, and so it cannot be said.
// (For every gene with a mutation in the cohort this is the number cBioPortal
// itself gives as "profiled".)
function cbioportalProfiledSamples(panelGenes, entrez) {
    let samples = 0;
    for (const [panelId, size] of Object.entries(CBIOPORTAL_STUDY.panels)) {
        const genes = panelGenes.get(panelId);
        if (!genes) return null;
        if (genes.has(entrez)) samples += size;
    }
    return samples;
}

// Split the mutation profiles into the groups to request: as many as keep each
// answer near rowsPerRequest, each with about the same number of sequenced
// samples (the largest studies are dealt out first, each to the lightest group
// so far). A row count that is not known is planned for as the largest.
function planCbioportalRequests(catalog, totalRows) {
    const { rowsPerRequest, maxRequests } = CBIOPORTAL_ALL_STUDIES;
    const wanted = Number.isFinite(totalRows) && totalRows >= 0 ? Math.ceil(totalRows / rowsPerRequest) : maxRequests;
    const count = Math.max(1, Math.min(maxRequests, wanted, catalog.profiles.length));
    const groups = Array.from({ length: count }, () => ({ samples: 0, ids: [] }));
    const samplesIn = (profile) => (catalog.studies.get(profile.studyId) || {}).samples || 1;
    [...catalog.profiles].sort((a, b) => samplesIn(b) - samplesIn(a)).forEach((profile) => {
        const lightest = groups.reduce((least, group) => (group.samples < least.samples ? group : least));
        lightest.samples += samplesIn(profile);
        lightest.ids.push(profile.id);
    });
    return groups.map((group) => group.ids).filter((ids) => ids.length > 0);
}

// What is kept of a gene's mutations as they arrive: which samples carry the
// change asked about, and which other changes touch the same residues.
function newCbioportalTally(proteinChange) {
    const target = normaliseProteinForCivicMatch(proteinChange || '');
    return {
        target,
        range: parseProteinResidueRange(target),
        rows: 0,
        samples: new Map(),      // sample ID → { studies: Set, germline }
        otherChanges: new Map(), // normalised change → { change, samples: Set }
        spellings: new Map()     // a protein change as spelled → { norm, range }
    };
}

function tallyCbioportalRows(tally, mutations) {
    (Array.isArray(mutations) ? mutations : []).forEach((m) => {
        if (!m || !m.sampleId) return;
        tally.rows += 1;
        const spelled = String(m.proteinChange || '').trim();
        if (!spelled) return;
        // The same few spellings come thousands of times over: read each once.
        let read = tally.spellings.get(spelled);
        if (!read) {
            read = { norm: normaliseProteinForCivicMatch(spelled), range: parseProteinResidueRange(spelled) };
            tally.spellings.set(spelled, read);
        }
        if (tally.target && read.norm === tally.target) {
            let sample = tally.samples.get(m.sampleId);
            if (!sample) {
                sample = { studies: new Set(), germline: false };
                tally.samples.set(m.sampleId, sample);
            }
            if (m.studyId) sample.studies.add(m.studyId);
            if (/germline/i.test(String(m.mutationStatus || ''))) sample.germline = true;
            return;
        }
        if (!tally.range || !read.range
            || read.range.start > tally.range.end || read.range.end < tally.range.start) return;
        let other = tally.otherChanges.get(read.norm);
        if (!other) {
            other = { change: spelled, samples: new Set() };
            tally.otherChanges.set(read.norm, other);
        }
        // Of two spellings of one change ("G93AFS*66", "G93Afs*66") the same
        // one is shown whichever arrived first: the one with lower case in it.
        if (spelled > other.change) other.change = spelled;
        other.samples.add(m.sampleId);
    });
}

// The tally as the card and the AI review read it. Samples are counted by ID,
// not summed over studies: studies share them (one TCGA tumor is in six, one
// MSK tumor in twelve), and the sum makes TP53 R175H's 3,202 samples 6,933.
function summariseCbioportalTally(tally, catalog) {
    const perStudy = new Map();
    const sampleRefs = [];
    let germlineSamples = 0;
    tally.samples.forEach((sample, sampleId) => {
        if (sample.germline) germlineSamples += 1;
        sample.studies.forEach((studyId) => perStudy.set(studyId, (perStudy.get(studyId) || 0) + 1));
        // Any one of its studies can say what kind of tumor the sample is. The
        // choice, like the order below, must not turn on which request
        // answered first.
        const [studyId] = [...sample.studies].sort();
        if (studyId) sampleRefs.push({ sampleId, studyId });
    });
    sampleRefs.sort((a, b) => (a.sampleId < b.sampleId ? -1 : a.sampleId > b.sampleId ? 1 : 0));
    const studies = [...perStudy.entries()].map(([id, samples]) => {
        const known = catalog.studies.get(id);
        return { id, name: known ? known.name : id, samples, studySamples: known ? known.samples : 0 };
    }).sort((a, b) => b.samples - a.samples || a.name.localeCompare(b.name));
    const otherChanges = [...tally.otherChanges.values()]
        .map((other) => ({ change: other.change, samples: other.samples.size }))
        .sort((a, b) => b.samples - a.samples || a.change.localeCompare(b.change));
    const { start, end } = tally.range || {};
    return {
        variant: tally.target,
        samples: tally.samples.size,
        germlineSamples,
        sampleRefs,
        studies,
        residues: tally.range ? (start === end ? `residue ${start}` : `residues ${start}–${end}`) : '',
        otherChanges,
        geneMutations: tally.rows
    };
}

/*
 * Look for one protein change in every study that has mutation data.
 *
 * Resolves summariseCbioportalTally's summary with { studiesTotal,
 * studiesSearched }. A group of studies whose request fails (after one retry)
 * is left out and counted, so "not found" is never said of studies that were
 * not read. Rejects when cBioPortal cannot be asked at all.
 *
 * `have`: one study's rows that the caller is fetching anyway —
 * { profileId, rows: a promise of that profile's mutations of the gene }.
 * They are read from there instead of being downloaded a second time (the
 * prevalence cohort is the largest study there is: 26,720 rows for TP53).
 */
async function searchCbioportalAllStudies(entrez, proteinChange, have = null) {
    const everything = await fetchCbioportalCatalog();
    if (everything.profiles.length === 0) throw new Error('cBioPortal listed no studies with mutation data');
    const held = have ? everything.profiles.filter((profile) => profile.id === have.profileId) : [];
    // (Read below, if the search gets that far. Their failure is the caller's
    // to report either way, and must not surface as an unhandled rejection.)
    if (have) Promise.resolve(have.rows).catch(() => {});
    const catalog = held.length > 0
        ? { ...everything, profiles: everything.profiles.filter((profile) => profile.id !== have.profileId) }
        : everything;
    const ask = (projection, profileIds) => fetchWithRetry(
        `${CBIOPORTAL_API}/mutations/fetch?projection=${projection}`,
        {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
            body: JSON.stringify({ entrezGeneIds: [entrez], molecularProfileIds: profileIds })
        }, API_TIMEOUT_MS.cbioportalAllStudies, { attempts: 2 });

    // projection=META: the row count in a header, and no rows.
    let totalRows = 0;
    if (catalog.profiles.length > 0) {
        const counted = await ask('META', catalog.profiles.map((profile) => profile.id));
        if (!counted.ok) throw new Error(`cBioPortal mutation count failed (${counted.status})`);
        const header = counted.headers && typeof counted.headers.get === 'function' ? counted.headers.get('total-count') : null;
        totalRows = header === null || header === '' ? NaN : Number(header);
    }

    const groups = planCbioportalRequests(catalog, totalRows);
    const tally = newCbioportalTally(proteinChange);
    let unread = 0;
    let lastFailure = null;
    let next = 0;
    const readHeld = async () => {
        try {
            tallyCbioportalRows(tally, await have.rows);
        } catch (err) {
            lastFailure = err;
            unread += held.length;
        }
    };
    const readGroups = async () => {
        while (next < groups.length) {
            const profileIds = groups[next++];
            try {
                const res = await ask('SUMMARY', profileIds);
                if (!res.ok) throw new Error(`cBioPortal mutations fetch failed (${res.status})`);
                tallyCbioportalRows(tally, await res.json());
            } catch (err) {
                console.warn('cBioPortal all-studies request failed', err);
                lastFailure = err;
                unread += profileIds.length;
            }
        }
    };
    await Promise.all([
        ...Array.from({ length: Math.min(CBIOPORTAL_ALL_STUDIES.concurrency, groups.length) }, readGroups),
        ...(held.length > 0 ? [readHeld()] : [])
    ]);
    const studiesTotal = everything.profiles.length;
    if (unread >= studiesTotal) throw lastFailure || new Error('cBioPortal mutations fetch failed');
    return { ...summariseCbioportalTally(tally, everything), studiesTotal, studiesSearched: studiesTotal - unread };
}

// The all-studies result as the AI review is given it.
function cbioportalAllStudiesForAi(gene, found, cancerTypes, cancerTypeSamples) {
    return {
        gene,
        variant: found.variant,
        studies_with_mutation_data: found.studiesTotal,
        studies_searched: found.studiesSearched,
        gene_mutation_records_read: found.geneMutations,
        variant_samples: found.samples,
        variant_samples_called_germline: found.germlineSamples,
        variant_studies_total: found.studies.length,
        variant_studies: found.studies.slice(0, 25).map((study) => ({
            study_id: study.id,
            name: study.name,
            variant_samples: study.samples,
            sequenced_samples: study.studySamples || null
        })),
        cancer_type_breakdown: cancerTypes.map(([cancer_type, count]) => ({ cancer_type, count })),
        // How many of the samples the breakdown is of: all of them, or an evenly spaced subset.
        cancer_type_breakdown_samples: cancerTypeSamples,
        cancer_type_breakdown_capped: cancerTypeSamples < found.samples,
        other_changes_at_same_residues: {
            residues: found.residues || null,
            total: found.otherChanges.length,
            changes: found.otherChanges.slice(0, 15)
        },
        note: 'Distinct sample IDs across every cBioPortal study with mutation data. Studies share samples (each is counted once), '
            + 'include cell lines, xenografts and blood-derived cohorts, and do not all sequence this gene: '
            + 'these are sightings, not a prevalence. variant_studies lists each study the variant is in; a sample can be in several.'
    };
}

// Draw the "All cBioPortal studies" section: where the variant was seen, in
// what kinds of tumor, and what else has been seen at the same residues.
function renderCbioportalAllStudies(section, { gene, found, cancerTypes = [], cancerTypeSamples = found.samples }) {
    const add = (parent, tag, css, text) => {
        const node = document.createElement(tag);
        if (css) node.style.cssText = css;
        if (text !== undefined) node.textContent = text;
        parent.appendChild(node);
        return node;
    };
    const plural = (n, one, many = `${one}s`) => `${n.toLocaleString()} ${n === 1 ? one : many}`;
    const complete = found.studiesSearched >= found.studiesTotal;
    section.innerHTML = '';
    add(section, 'div', 'font-size:0.84rem;font-weight:600;', 'All cBioPortal studies');
    add(section, 'div', 'font-size:0.78rem;color:#6b7280;margin-bottom:4px;',
        `${plural(found.studiesTotal, 'study', 'studies')} with mutation data · ${plural(found.geneMutations, `${gene} mutation`)} read`);
    if (!complete) {
        add(section, 'div', 'font-size:0.8rem;color:#b45309;margin-bottom:4px;',
            `Only ${found.studiesSearched.toLocaleString()} of the ${found.studiesTotal.toLocaleString()} studies answered, so this search is incomplete.`);
    }

    const seen = add(section, 'div', 'font-size:0.86rem;margin-bottom:2px;');
    add(seen, 'strong', '', `${found.variant}:`);
    if (found.samples > 0) {
        seen.appendChild(document.createTextNode(` ${plural(found.samples, 'sample')} in ${plural(found.studies.length, 'study', 'studies')}`
            + (found.germlineSamples > 0 ? ` (${found.germlineSamples.toLocaleString()} called germline)` : '')));
    } else {
        seen.appendChild(document.createTextNode(complete ? ' not found in any study' : ' not found in the studies that answered'));
    }

    const studyItem = (list, study) => {
        const li = add(list, 'li');
        const link = add(li, 'a', '', `${study.name} ↗`);
        link.href = cbioportalGeneInStudyUrl(study.id, gene);
        link.target = '_blank';
        link.rel = 'noopener noreferrer';
        li.appendChild(document.createTextNode(study.studySamples > 0
            ? ` — ${study.samples.toLocaleString()} of ${plural(study.studySamples, 'sample')}`
            : ` — ${plural(study.samples, 'sample')}`));
    };
    const listCss = 'margin:0.2rem 0 0.3rem;font-size:0.82rem;padding-left:1.2rem;line-height:1.5;';
    if (found.studies.length > 0) {
        const shown = found.studies.slice(0, CBIOPORTAL_ALL_STUDIES.studiesShown);
        const list = add(section, 'ul', listCss);
        shown.forEach((study) => studyItem(list, study));
        if (found.studies.length > shown.length) {
            const more = add(section, 'details');
            add(more, 'summary', 'font-size:0.82rem;cursor:pointer;', plural(found.studies.length - shown.length, 'more study', 'more studies'));
            const rest = add(more, 'ul', listCss);
            found.studies.slice(shown.length).forEach((study) => studyItem(rest, study));
        }
    }

    if (cancerTypes.length > 0) {
        add(section, 'div', 'font-size:0.84rem;font-weight:600;margin-top:0.4rem;',
            `Tumor types with ${found.variant}, all studies${cancerTypeSamples < found.samples
                ? ` (${cancerTypeSamples.toLocaleString()} of the ${found.samples.toLocaleString()} samples)` : ''}:`);
        const shown = cancerTypes.slice(0, 8);
        add(section, 'div', 'font-size:0.82rem;color:#374151;line-height:1.5;',
            shown.map(([type, n]) => `${type} (${n.toLocaleString()})`).join(' · ')
            + (cancerTypes.length > shown.length ? ` · +${cancerTypes.length - shown.length} more` : ''));
    }

    if (found.otherChanges.length > 0) {
        const others = add(section, 'details', 'margin-top:0.3rem;');
        add(others, 'summary', 'font-size:0.82rem;cursor:pointer;',
            `Other ${gene} changes at ${found.residues} (${found.otherChanges.length.toLocaleString()})`);
        const list = add(others, 'ul', listCss);
        const shown = found.otherChanges.slice(0, CBIOPORTAL_ALL_STUDIES.changesShown);
        shown.forEach((other) => add(list, 'li', '', `${other.change} — ${plural(other.samples, 'sample')}`));
        if (found.otherChanges.length > shown.length) {
            add(list, 'li', 'list-style:none;color:#6b7280;', `+${found.otherChanges.length - shown.length} more`);
        }
    }

    add(section, 'div', 'font-size:0.75rem;color:#9ca3af;margin-top:6px;',
        'Studies share samples, so each sample ID is counted once. They include cell lines, xenografts and blood-derived cohorts, '
        + 'and not every study sequences this gene: these are sightings, not a prevalence. Research use only.');
}

// Cancer Prevalence card. `proteinChange` (optional) is matched against the
// cohort's protein changes after single-letter normalization, and looked for
// in every study with mutation data; without it the card shows gene-level
// prevalence only.
// Results land in extras.cbioportal_prevalence (the cohort) and
// extras.cbioportal_all_studies for the AI-review payload.
function createCbioportalCard({ container, gene, proteinChange, extras }) {
    if (!gene) return null;
    const card = document.createElement('div');
    card.className = 'card';
    const title = document.createElement('h3');
    title.textContent = 'Cancer Prevalence';
    applyCardTheme(card, 'Cancer Prevalence');
    card.appendChild(title);
    const content = document.createElement('div');
    content.className = 'card-content';

    const sourceLine = document.createElement('div');
    sourceLine.style.cssText = 'font-size:0.78rem;color:#6b7280;margin-bottom:4px;';
    sourceLine.textContent = `${CBIOPORTAL_STUDY.name} · ${CBIOPORTAL_STUDY.totalSamples.toLocaleString()} sequenced tumors (cBioPortal)`;
    content.appendChild(sourceLine);

    const linkEl = document.createElement('a');
    linkEl.href = cbioportalGeneInStudyUrl(CBIOPORTAL_STUDY.id, gene);
    linkEl.target = '_blank';
    linkEl.rel = 'noopener noreferrer';
    linkEl.textContent = `View ${gene} on cBioPortal ↗`;
    content.appendChild(linkEl);

    const resultsDiv = document.createElement('div');
    resultsDiv.style.cssText = 'margin-top:0.4rem;';
    const spinner = document.createElement('div');
    spinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
    spinner.textContent = 'Loading cohort prevalence…';
    resultsDiv.appendChild(spinner);
    content.appendChild(resultsDiv);

    // The all-studies search has its own part of the card: it is asked
    // alongside the cohort, and neither's failure is the other's.
    const targetNorm = normaliseProteinForCivicMatch(proteinChange || '');
    const allStudiesDiv = document.createElement('div');
    if (targetNorm) {
        allStudiesDiv.setAttribute('data-cbioportal', 'all-studies');
        allStudiesDiv.style.cssText = 'margin-top:0.6rem;padding-top:0.5rem;border-top:1px solid #e5e7eb;';
        const waiting = document.createElement('div');
        waiting.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
        waiting.textContent = `Searching every cBioPortal study for ${targetNorm}…`;
        allStudiesDiv.appendChild(waiting);
        content.appendChild(allStudiesDiv);
    }
    card.appendChild(content);
    if (container) container.appendChild(card);

    // One decimal from 1% up, two below — and below 0.01%, two significant
    // figures: one tumor in 54,331 is 0.0018%, not "0.00%".
    const pct = (n, d) => {
        if (!(d > 0)) return 'n/a';
        const percent = (n / d) * 100;
        if (percent > 0 && percent < 0.01) return `${Number(percent.toPrecision(2))}%`;
        return `${percent.toFixed(percent < 1 ? 2 : 1)}%`;
    };
    const line = (html) => {
        const div = document.createElement('div');
        div.style.cssText = 'font-size:0.86rem;margin-bottom:2px;';
        div.innerHTML = html;
        return div;
    };

    let allStudiesAsked = false;
    const showAllStudies = async (entrez, cohortRows) => {
        try {
            const found = await searchCbioportalAllStudies(entrez, targetNorm, { profileId: CBIOPORTAL_STUDY.profileId, rows: cohortRows });
            const cap = CBIOPORTAL_ALL_STUDIES.cancerTypeCap;
            const asked = evenlySpaced(found.sampleRefs, cap);
            let cancerTypes = [];
            try {
                cancerTypes = countCbioportalCancerTypes(await fetchCbioportalCancerTypes(asked, cap), asked);
            } catch (e) {
                console.warn('cBioPortal all-studies cancer-type breakdown failed', e);
            }
            renderCbioportalAllStudies(allStudiesDiv, { gene, found, cancerTypes, cancerTypeSamples: asked.length });
            extras.cbioportal_all_studies = cbioportalAllStudiesForAi(gene, found, cancerTypes, asked.length);
        } catch (err) {
            console.warn('cBioPortal all-studies search failed', err);
            allStudiesDiv.innerHTML = `<div style="font-size:0.82rem;color:#9ca3af;">The other cBioPortal studies could not be searched for ${escapeHtml(targetNorm)} (${escapeHtml(describeUpstreamFailure(err))}).</div>`;
        }
    };

    (async () => {
        const entrez = await fetchCbioportalEntrezId(gene);
        if (!entrez) {
            resultsDiv.innerHTML = `<div style="font-size:0.82rem;color:#9ca3af;">Gene "${escapeHtml(gene)}" not found in cBioPortal.</div>`;
            allStudiesDiv.remove();
            return;
        }
        // The cohort's rows are asked for once and read twice: here, and by the
        // search of every study, of which the cohort is one.
        const cohortRows = fetchCbioportalCohortMutations(entrez);
        if (targetNorm) {
            allStudiesAsked = true;
            showAllStudies(entrez, cohortRows);
        }
        const [mutations, profiled] = await Promise.all([
            cohortRows,
            fetchCbioportalPanelGenes().then((panelGenes) => cbioportalProfiledSamples(panelGenes, entrez)).catch((err) => {
                console.warn('cBioPortal gene-panel lookup failed', err);
                return null;
            })
        ]);
        const cohortTotal = CBIOPORTAL_STUDY.totalSamples;
        const sourceNote = () => {
            const note = document.createElement('div');
            note.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
            note.textContent = `Source: cBioPortal (${CBIOPORTAL_STUDY.name}, ${CBIOPORTAL_STUDY.citation}: one institution's clinical tumor sequencing on a targeted panel — not population prevalence). Research use only.`;
            return note;
        };
        const aside = (text) => {
            const div = document.createElement('div');
            div.style.cssText = 'font-size:0.78rem;color:#6b7280;margin-bottom:2px;';
            div.textContent = text;
            return div;
        };
        const study = { id: CBIOPORTAL_STUDY.id, name: CBIOPORTAL_STUDY.name, citation: CBIOPORTAL_STUDY.citation, total_samples: cohortTotal };

        // A gene on no version of the panel was not sequenced: its absence from
        // the cohort says nothing, and "0 of 54,331 tumors" would say it does.
        if (profiled === 0) {
            resultsDiv.innerHTML = '';
            resultsDiv.appendChild(line(`<strong>${escapeHtml(gene)}:</strong> not on the MSK-IMPACT panel, so this cohort did not sequence it and cannot show how common its changes are.`));
            resultsDiv.appendChild(sourceNote());
            extras.cbioportal_prevalence = {
                study,
                gene,
                gene_profiled_samples: 0,
                variant: targetNorm || null,
                note: 'The gene is not on the cohort\'s sequencing panel: the cohort has no data on it, and a variant\'s absence from it is not evidence.'
            };
            return;
        }
        // Tumors sequenced for the gene: all of the cohort, or those on the
        // versions of the panel that have it. Not known (null): the whole cohort
        // stands in, and the card says that it does.
        const total = profiled === null ? cohortTotal : profiled;
        const partly = total < cohortTotal;
        const geneSamples = new Set(mutations.map((m) => m.sampleId).filter(Boolean));

        const matchedSampleSet = new Set();
        const changeCounts = {};
        mutations.forEach((m) => {
            const change = String(m.proteinChange || '').trim();
            if (change) changeCounts[change] = (changeCounts[change] || 0) + 1;
            if (targetNorm && normaliseProteinForCivicMatch(change) === targetNorm && m.sampleId) {
                matchedSampleSet.add(m.sampleId);
            }
        });

        resultsDiv.innerHTML = '';
        resultsDiv.appendChild(line(`<strong>${escapeHtml(gene)} mutated:</strong> ${geneSamples.size.toLocaleString()} of ${total.toLocaleString()} tumors${partly ? ` sequenced for ${escapeHtml(gene)}` : ''} (${pct(geneSamples.size, total)})`));
        if (partly) {
            resultsDiv.appendChild(aside(`The cohort's other ${(cohortTotal - total).toLocaleString()} tumors went through a version of the panel without ${gene}.`));
        } else if (profiled === null) {
            resultsDiv.appendChild(aside(`Which versions of the panel have ${gene} could not be checked: if not all do, these percentages are too low.`));
        }
        if (targetNorm) {
            if (matchedSampleSet.size > 0) {
                resultsDiv.appendChild(line(`<strong>${escapeHtml(targetNorm)} specifically:</strong> ${matchedSampleSet.size.toLocaleString()} tumor${matchedSampleSet.size === 1 ? '' : 's'} (${pct(matchedSampleSet.size, total)} of ${partly ? 'those sequenced' : 'cohort'}, ${pct(matchedSampleSet.size, geneSamples.size)} of ${escapeHtml(gene)}-mutant)`));
            } else {
                resultsDiv.appendChild(line(`<strong>${escapeHtml(targetNorm)}:</strong> not seen in this cohort`));
            }
        }

        // Top protein changes in the gene, for context.
        const topChanges = Object.entries(changeCounts).sort((a, b) => b[1] - a[1]).slice(0, 5);
        if (topChanges.length > 0) {
            const topDet = document.createElement('details');
            const topSum = document.createElement('summary');
            topSum.style.cssText = 'font-size:0.82rem;cursor:pointer;';
            topSum.textContent = `Most frequent ${gene} changes in this cohort`;
            topDet.appendChild(topSum);
            const ul = document.createElement('ul');
            ul.style.cssText = 'margin-top:0.3rem;font-size:0.82rem;padding-left:1.2rem;line-height:1.5;';
            topChanges.forEach(([change, n]) => {
                const li = document.createElement('li');
                li.textContent = `${change} — ${n.toLocaleString()}`;
                ul.appendChild(li);
            });
            topDet.appendChild(ul);
            resultsDiv.appendChild(topDet);
        }

        // Tumor-type breakdown — for the exact variant when matched, else the gene.
        const breakdownIds = matchedSampleSet.size > 0 ? [...matchedSampleSet] : [...geneSamples];
        const breakdownLabel = matchedSampleSet.size > 0 ? targetNorm : `${gene}-mutant`;
        let breakdown = [];
        // More carriers than are asked their tumor type (TP53 is mutated in
        // 24,541 of the cohort's tumors): a thousand taken evenly through them.
        const CAP = CBIOPORTAL_ALL_STUDIES.cancerTypeCap;
        const asked = evenlySpaced(breakdownIds, CAP).map((sampleId) => ({ sampleId, studyId: CBIOPORTAL_STUDY.id }));
        const breakdownCapped = breakdownIds.length > asked.length;
        try {
            breakdown = countCbioportalCancerTypes(await fetchCbioportalCancerTypes(asked, CAP), asked);
        } catch (e) {
            console.warn('cBioPortal cancer-type breakdown failed', e);
        }
        if (breakdown.length > 0) {
            const bkTitle = document.createElement('div');
            bkTitle.style.cssText = 'font-size:0.84rem;font-weight:600;margin-top:0.4rem;';
            bkTitle.textContent = `Tumor types with ${breakdownLabel}${breakdownCapped
                ? ` (${asked.length.toLocaleString()} of the ${breakdownIds.length.toLocaleString()} tumors)` : ''}:`;
            resultsDiv.appendChild(bkTitle);
            const shown = breakdown.slice(0, 8);
            const bkDiv = document.createElement('div');
            bkDiv.style.cssText = 'font-size:0.82rem;color:#374151;line-height:1.5;';
            bkDiv.textContent = shown.map(([ct, n]) => `${ct} (${n.toLocaleString()})`).join(' · ')
                + (breakdown.length > shown.length ? ` · +${breakdown.length - shown.length} more` : '');
            resultsDiv.appendChild(bkDiv);
        }

        resultsDiv.appendChild(sourceNote());

        extras.cbioportal_prevalence = {
            study,
            gene,
            // The denominator: the cohort's tumors sequenced for this gene (null: could not be checked).
            gene_profiled_samples: profiled,
            gene_mutant_samples: geneSamples.size,
            variant: targetNorm || null,
            variant_samples: targetNorm ? matchedSampleSet.size : null,
            top_protein_changes: topChanges.map(([change, n]) => ({ change, count: n })),
            cancer_type_breakdown: breakdown.map(([cancer_type, n]) => ({ cancer_type, count: n })),
            cancer_type_breakdown_for: breakdownLabel,
            cancer_type_breakdown_samples: asked.length,
            cancer_type_breakdown_capped: breakdownCapped,
            note: 'Single-institution clinical tumor-sequencing cohort on a targeted panel; frequencies are among the tumors sequenced for the gene '
                + '(gene_profiled_samples), not population or incidence figures.'
        };
    })().catch((err) => {
        console.warn('cBioPortal prevalence card failed', err);
        resultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">cBioPortal unavailable.</div>';
        // Where the gene itself could not be looked up, nothing was searched.
        if (!allStudiesAsked) allStudiesDiv.remove();
    });

    return card;
}

/*
 * ── ClinGen Evidence Repository (eRepo) ─────────────────────────────────────
 *
 * Expert-panel (VCEP) variant classifications with ACMG criteria applied —
 * higher-confidence than aggregate ClinVar for the variants they cover. The
 * API is CORS-open and indexes GRCh37 NC_ genomic HGVS, which we can build
 * from the resolved coordinate, so one exact-match GET answers the question
 * regardless of which transcript version the panel used.
 */

// GRCh37 RefSeq chromosome accession for a chromosome name — the inverse of
// assemblyFromNcAccession's table. Returns null for MT/unknown.
function grch37NcAccession(chrom) {
    const bare = String(chrom || '').replace(/^chr/i, '').toUpperCase();
    const num = bare === 'X' ? 23 : bare === 'Y' ? 24 : parseInt(bare, 10);
    const version = GRCH37_NC_VERSIONS[num];
    if (!version) return null;
    return `NC_${String(num).padStart(6, '0')}.${version}`;
}

// Look up ClinGen eRepo classifications for a GRCh37 genomic HGVS string
// ("chr7:g.140453136A>T"). Returns { total, entries: [{ gene, classification,
// panel, published, caid, url }] } or null when the variant has no
// expert-panel record (the common case — most variants are not VCEP-curated).
async function fetchClingenErepo(gVariant) {
    const m = String(gVariant || '').match(/^chr([0-9XY]+):g\.(.+)$/i);
    if (!m) return null;
    const acc = grch37NcAccession(m[1]);
    if (!acc) return null;
    const hgvs = `${acc}:g.${m[2]}`;
    const url = `https://erepo.clinicalgenome.org/evrepo/api/classifications?hgvs=${encodeURIComponent(hgvs)}`;
    const res = await fetchWithTimeout(url, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.clingen);
    if (!res.ok) throw new Error(`ClinGen eRepo request failed (${res.status})`);
    const data = await res.json();
    const records = Array.isArray(data?.variantInterpretations) ? data.variantInterpretations : [];
    if (records.length === 0) return null;
    const entries = records.slice(0, 3).map((rec) => {
        const guideline = (Array.isArray(rec.guidelines) ? rec.guidelines : [])[0] || {};
        const agent = (Array.isArray(guideline.agents) ? guideline.agents : [])[0] || {};
        return {
            gene: rec.gene?.label || '',
            classification: guideline.outcome?.label || agent.outcome?.label || '',
            panel: agent.affiliation || '',
            published: rec.publishedDate || '',
            caid: rec.caid || '',
            // The API @id maps 1:1 onto the human-readable UI page.
            url: String(rec['@id'] || '').replace('/api/interpretation/', '/ui/classification/')
        };
    }).filter((e) => e.classification);
    if (entries.length === 0) return null;
    return { total: records.length, entries };
}

/*
 * ── gnomAD gene constraint ──────────────────────────────────────────────────
 *
 * pLI / LOEUF / missense-Z say how tolerant a gene is to loss-of-function and
 * missense variation — crucial context when interpreting truncating variants.
 * One CORS-open GraphQL query against the gnomAD API (v2, GRCh37 — the
 * exome-heavy dataset constraint was computed on).
 */
const GNOMAD_API_URL = 'https://gnomad.broadinstitute.org/api';

/*
 * gnomAD's mitochondrial call set.
 *
 * gnomAD keeps mitochondrial variants apart from the nuclear ones: a call set
 * of its own, which counts carriers by heteroplasmy (homoplasmic — at least
 * 95 % of a person's copies; heteroplasmic — 10 to 95 %), reached through its
 * own query, on the one sequence both assemblies share, and absent from v2
 * altogether. The v4 proxy looks up nuclear variants only: asked for one on
 * "M" it tried a liftover, Ensembl rejected the chromosome name, and the card
 * told the reader "the Ensembl liftover service is not responding … try again
 * shortly" — for every mitochondrial variant, every time; the v2 link beside
 * it opened a gnomAD page saying v2 has no such variants. The call set is read
 * here instead, with one query against gnomAD's CORS-open API (the same one
 * gene constraint comes from).
 */
const GNOMAD_MITOCHONDRIAL_DATASET = 'gnomAD mitochondrial call set';

// "M-1555-A-G" — the id gnomAD files a mitochondrial variant under (VCF-style
// alleles; no liftover, the sequence is the same in both builds). '' when the
// alleles are not plain bases.
function gnomadMitochondrialId(pos, ref, alt) {
    const position = Number.parseInt(pos, 10);
    const r = String(ref || '').toUpperCase();
    const a = String(alt || '').toUpperCase();
    if (!Number.isInteger(position) || position < 1 || !/^[ACGT]+$/.test(r) || !/^[ACGT]+$/.test(a)) return '';
    return `M-${position}-${r}-${a}`;
}

function gnomadMitochondrialUrl(variantId) {
    return variantId ? `https://gnomad.broadinstitute.org/variant/${variantId}?dataset=gnomad_r4` : '';
}

// gnomAD's carrier counts for one group of people (a genetic-ancestry group,
// a mitochondrial haplogroup) with the two shares worked out, the way the
// totals are. Groups gnomAD gives no id are left out.
function gnomadMitochondrialGroups(list) {
    return [].concat(list || []).filter(group => group && group.id).map((group) => {
        const an = Number(group.an);
        const share = count => (an > 0 && count != null && Number.isFinite(Number(count)) ? Number(count) / an : null);
        return { id: String(group.id), an: group.an, ac_hom: group.ac_hom, ac_het: group.ac_het,
            af_hom: share(group.ac_hom), af_het: share(group.ac_het) };
    });
}

// Resolves to { status: 'found', variant_id, an, ac_hom, ac_het, af_hom, af_het,
// max_heteroplasmy, populations, haplogroups, … } or { status: 'not_found',
// variant_id, … }; null when the alleles cannot be written as a gnomAD id.
// Throws when gnomAD could not be asked, so "not in gnomAD" is never said on
// the strength of an outage.
async function fetchGnomadMitochondrial(pos, ref, alt) {
    const variantId = gnomadMitochondrialId(pos, ref, alt);
    if (!variantId) return null;
    const totals = 'variant_id an ac_hom ac_het max_heteroplasmy';
    // The same counts per genetic-ancestry group and per haplogroup: what
    // gnomAD's own page tabulates. Only the totals used to be read, so a
    // variant common in one haplogroup and absent elsewhere looked the same as
    // one spread thinly over all of them.
    const breakdown = 'populations { id an ac_hom ac_het } haplogroups { id an ac_hom ac_het }';
    const ask = async (fields) => {
        const query = `query($id: String!) {
        mitochondrial_variant(variant_id: $id, dataset: gnomad_r4) {
            ${fields}
        }
    }`;
        const res = await fetchWithTimeout(GNOMAD_API_URL, {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
            body: JSON.stringify({ query, variables: { id: variantId } })
        }, API_TIMEOUT_MS.gnomadV4);
        if (!res.ok) {
            const err = new Error(`gnomAD request failed (${res.status})`);
            err.status = res.status;
            throw err;
        }
        return res.json();
    };
    let data;
    try {
        data = await ask(`${totals} ${breakdown}`);
    } catch (err) {
        // 400 is gnomAD refusing the query itself — a field it no longer has.
        // The totals are worth more than nothing: ask for those alone.
        if (!err || err.status !== 400) throw err;
        data = await ask(totals);
    }
    const hit = data && data.data && data.data.mitochondrial_variant;
    const base = { dataset: GNOMAD_MITOCHONDRIAL_DATASET, variant_id: variantId };
    if (!hit) {
        // A variant gnomAD does not hold comes back as a "Variant not found"
        // error beside null data. Any other error is a failure to answer.
        const messages = ((data && data.errors) || []).map((e) => String((e && e.message) || ''));
        if (messages.some((m) => !/not found/i.test(m))) throw new Error(`gnomAD: ${messages.join('; ')}`);
        return { status: 'not_found', ...base };
    }
    const an = Number(hit.an);
    const share = (count) => (an > 0 && Number.isFinite(Number(count)) && count != null ? Number(count) / an : null);
    return {
        status: 'found',
        ...base,
        an: hit.an,
        ac_hom: hit.ac_hom,
        ac_het: hit.ac_het,
        af_hom: share(hit.ac_hom),
        af_het: share(hit.ac_het),
        max_heteroplasmy: hit.max_heteroplasmy,
        populations: gnomadMitochondrialGroups(hit.populations),
        haplogroups: gnomadMitochondrialGroups(hit.haplogroups),
        note: 'ac_hom / af_hom count carriers with the variant in at least 95% of their mitochondrial copies (homoplasmic); ac_het / af_het those with it in 10-95% (heteroplasmic). '
            + 'populations gives the same counts per gnomAD genetic-ancestry group, haplogroups per mitochondrial haplogroup; an is the number of people in the group.'
    };
}

/*
 * A table in a card's folded section, in a box that scrolls sideways where
 * the card is narrower than the table.
 *
 * A card cuts off what runs past its edge, and its width follows the window
 * (three columns of cards, two below 980 px, one below 640 px). Measured in
 * Chromium, the v4.1 population table is 351 px wide: it fits a 372 px card
 * by reaching into the card's padding, loses 11 px of its AN column in a
 * 358 px one (a phone) and all of that column, with part of AC, at 288 px —
 * and a number that has lost its last digits still reads as a number.
 *
 * `intoPadding`: the box reaches into the card's right padding as those tables
 * do, so that nothing changes where they fit today — the table scrolls exactly
 * where digits used to be cut off.
 *
 * Not every browser shows a scrollbar (phones and macOS show none until the
 * box is scrolled), and without one a table that scrolls looks just like one
 * that is cut off. So the side that has more to show is shaded: a shadow fixed
 * to the box's edge, covered by a white patch that travels with the table and
 * arrives over the shadow when that end of the table is in view.
 */
const SCROLL_SHADE = [
    'linear-gradient(to right, #fff 30%, rgba(255,255,255,0)) left center / 28px 100% no-repeat local',
    'linear-gradient(to left, #fff 30%, rgba(255,255,255,0)) right center / 28px 100% no-repeat local',
    'radial-gradient(farthest-side at 0 50%, rgba(0,0,0,0.36), rgba(0,0,0,0)) left center / 14px 100% no-repeat scroll',
    'radial-gradient(farthest-side at 100% 50%, rgba(0,0,0,0.36), rgba(0,0,0,0)) right center / 14px 100% no-repeat scroll'
].join(', ');
function scrollableTable(table, { intoPadding = false } = {}) {
    const wrap = document.createElement('div');
    wrap.className = 'table-scroll';
    wrap.style.cssText = `overflow-x:auto;${intoPadding ? 'margin-right:-1rem;' : ''}background:${SCROLL_SHADE};`;
    wrap.appendChild(table);
    return wrap;
}

// Fill the gnomAD card's lower section for a mitochondrial variant: the two
// carrier frequencies, what they mean, and a link to gnomAD's own page.
// `result` is fetchGnomadMitochondrial()'s answer, or null when gnomAD could
// not be read.
function renderGnomadMitochondrial(container, variantId, result) {
    container.textContent = '';
    const muted = (text) => {
        const el = document.createElement('div');
        el.style.cssText = 'font-size:0.82rem;color:#9ca3af;';
        el.textContent = text;
        container.appendChild(el);
    };
    if (!result) {
        muted('gnomAD\'s mitochondrial call set could not be read.');
    } else if (result.status !== 'found') {
        muted(`Not in gnomAD's mitochondrial call set (queried: ${variantId}).`);
    } else {
        // "Homoplasmic AF: 0.1117% AC/AN: 63/56401" on one line, as the rows of
        // the other two sections are. (Plain text between the labels: the card's
        // stylesheet puts a <span> on a line of its own.)
        const row = (label, count, share) => {
            const el = document.createElement('div');
            const strong = (text) => {
                const node = document.createElement('strong');
                node.textContent = text;
                el.appendChild(node);
            };
            const plain = (text) => el.appendChild(document.createTextNode(text));
            strong(`${label} AF:`);
            plain(` ${share != null ? `${(share * 100).toFixed(4)}%` : 'N/A'} `);
            strong('AC/AN:');
            plain(` ${count != null ? count : '—'}/${result.an != null ? result.an : '—'}`);
            container.appendChild(el);
        };
        row('Homoplasmic', result.ac_hom, result.af_hom);
        row('Heteroplasmic', result.ac_het, result.af_het);
        const highest = Number(result.max_heteroplasmy);
        muted('Homoplasmic: in at least 95% of a carrier\'s mitochondrial copies; heteroplasmic: in 10–95%.'
            + (highest > 0 ? ` Highest level seen: ${Number((highest * 100).toFixed(1))}%.` : ''));
    }
    const url = gnomadMitochondrialUrl(variantId);
    if (url) {
        const link = document.createElement('a');
        link.href = url;
        link.target = '_blank';
        link.rel = 'noopener noreferrer';
        link.textContent = 'View on gnomAD (mitochondrial)';
        container.appendChild(link);
    }
    if (result && result.status === 'found') {
        // Who the carriers are: by genetic-ancestry group and by haplogroup,
        // folded away under the link like the population tables of the
        // nuclear data sets. (Not where nobody carries it: a table of noughts
        // says nothing.)
        const breakdown = (summary, heading, groups, label) => {
            const rows = [].concat(groups || []);
            if (!rows.some(group => Number(group.ac_hom) > 0 || Number(group.ac_het) > 0)) return;
            const details = document.createElement('details');
            const summaryEl = document.createElement('summary');
            summaryEl.textContent = summary;
            details.appendChild(summaryEl);
            const table = document.createElement('table');
            table.style.width = '100%';
            table.style.borderCollapse = 'collapse';
            // (A size down from the other tables of this card, and closer set:
            // "25 (0.0968%)" twice over ran 24 px past the card's edge, where
            // it is cut off. Measured in Chromium: it now needs 324 to 328 px of
            // a 336 px card, and is stretched to the card's width.)
            table.style.fontSize = '0.82rem';
            const cell = (tag, text, tr) => {
                const el = document.createElement(tag);
                el.textContent = text;
                el.style.padding = '0.25rem 0.3rem';
                if (tag === 'th') {
                    el.style.textAlign = 'left';
                    el.style.borderBottom = '1px solid #e0e0e0';
                }
                tr.appendChild(el);
            };
            const thead = document.createElement('thead');
            const head = document.createElement('tr');
            [heading, 'Homoplasmic', 'Heteroplasmic', 'AN'].forEach(text => cell('th', text, head));
            thead.appendChild(head);
            table.appendChild(thead);
            const tbody = document.createElement('tbody');
            // "21 (0.1465%)": carriers, and their share of the group.
            const carriers = (count, share) => (count == null ? '—'
                : `${count}${share != null ? ` (${(share * 100).toFixed(4)}%)` : ''}`);
            for (const group of rows) {
                const tr = document.createElement('tr');
                [label(group.id), carriers(group.ac_hom, group.af_hom), carriers(group.ac_het, group.af_het),
                    group.an != null ? String(group.an) : '—'].forEach(text => cell('td', text, tr));
                tbody.appendChild(tr);
            }
            table.appendChild(tbody);
            // Where the card is narrower still (a phone), the table scrolls
            // sideways inside it rather than losing its last column.
            details.appendChild(scrollableTable(table));
            container.appendChild(details);
        };
        // (Ancestry groups in capitals, as the other tables of this card have them.)
        breakdown('Population details', 'Population', result.populations, id => id.toUpperCase());
        breakdown('Haplogroup details', 'Haplogroup', result.haplogroups, id => id);
    }
}

async function fetchGnomadConstraint(gene) {
    const query = `query($symbol: String!) {
        gene(gene_symbol: $symbol, reference_genome: GRCh37) {
            gnomad_constraint { pli oe_lof oe_lof_upper mis_z oe_mis syn_z }
        }
    }`;
    const res = await fetchWithTimeout(GNOMAD_API_URL, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
        body: JSON.stringify({ query, variables: { symbol: gene } })
    }, API_TIMEOUT_MS.gnomadV4);
    if (!res.ok) throw new Error(`gnomAD constraint request failed (${res.status})`);
    const data = await res.json();
    return data?.data?.gene?.gnomad_constraint || null;
}

// Append a compact "Gene constraint" section to a card's content element.
// Stored in extras.gnomad_constraint for the AI-review payload.
function appendGnomadConstraintSection(contentEl, gene, extras) {
    if (!gene || !contentEl) return;
    const wrap = document.createElement('div');
    contentEl.appendChild(wrap);
    fetchGnomadConstraint(gene).then((c) => {
        if (!c) return; // gene unknown to gnomAD — say nothing
        extras.gnomad_constraint = { gene, ...c };
        const divider = document.createElement('hr');
        divider.style.cssText = 'margin:0.5rem 0;border:none;border-top:1px solid #e5e7eb;';
        wrap.appendChild(divider);
        const header = document.createElement('div');
        header.style.cssText = 'font-size:0.78rem;font-weight:600;color:#6b7280;margin-bottom:0.2rem;';
        header.textContent = `Gene constraint · ${gene} (gnomAD v2)`;
        wrap.appendChild(header);
        const fmt = (v, digits = 2) => (v === null || v === undefined || Number.isNaN(Number(v)) ? '—' : Number(v).toFixed(digits));
        const line = document.createElement('div');
        line.style.cssText = 'font-size:0.84rem;';
        line.title = 'pLI ≥0.9 and LOEUF <0.35 suggest intolerance to loss-of-function; missense Z >3 suggests missense constraint. o/e = observed/expected.';
        line.textContent = `pLI ${fmt(c.pli)} · LOEUF ${fmt(c.oe_lof_upper)} · missense Z ${fmt(c.mis_z)} · o/e mis ${fmt(c.oe_mis)}`;
        wrap.appendChild(line);
    }).catch((err) => {
        console.warn('gnomAD constraint fetch failed', err);
    });
}

/*
 * ── DGIdb drug–gene interactions ────────────────────────────────────────────
 *
 * Aggregated interaction claims (approved and investigational compounds) from
 * DGIdb's CORS-open GraphQL API. Rendered as a tab of the FDA drugs card,
 * clearly labelled — it complements, not replaces, the FDA-approval views.
 */
async function fetchDgidbInteractions(gene) {
    const query = `query($names: [String!]) {
        genes(names: $names) {
            nodes {
                name
                interactions {
                    drug { name approved }
                    interactionScore
                    interactionTypes { type directionality }
                    sources { sourceDbName }
                }
            }
        }
    }`;
    const res = await fetchWithTimeout('https://dgidb.org/api/graphql', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json', 'Accept': 'application/json' },
        body: JSON.stringify({ query, variables: { names: [gene] } })
    }, API_TIMEOUT_MS.dgidb);
    if (!res.ok) throw new Error(`DGIdb request failed (${res.status})`);
    const data = await res.json();
    const node = data?.data?.genes?.nodes?.[0];
    if (!node) return null;
    return (Array.isArray(node.interactions) ? node.interactions : [])
        .map((i) => ({
            drug: i?.drug?.name || '',
            approved: Boolean(i?.drug?.approved),
            score: Number(i?.interactionScore) || 0,
            types: (Array.isArray(i?.interactionTypes) ? i.interactionTypes : []).map((t) => t?.type).filter(Boolean),
            sources: (Array.isArray(i?.sources) ? i.sources : []).map((s) => s?.sourceDbName).filter(Boolean)
        }))
        .filter((i) => i.drug)
        .sort((a, b) => b.score - a.score);
}

// DGIdb tab panel for the FDA drugs card. Results land in extras.dgidb for the
// AI-review payload.
function renderDgidbPanel(panel, gene, extras) {
    const linkEl = document.createElement('a');
    linkEl.href = `https://dgidb.org/results?searchType=gene&searchTerms=${encodeURIComponent(gene)}`;
    linkEl.target = '_blank';
    linkEl.rel = 'noopener noreferrer';
    linkEl.textContent = 'DGIdb drug–gene interaction database ↗';
    panel.appendChild(linkEl);

    const note = document.createElement('div');
    note.style.cssText = 'font-size:0.8rem;color:#6b7280;margin:2px 0 6px;';
    note.textContent = `Aggregated interaction claims for ${gene} — includes investigational compounds, not only FDA-approved drugs.`;
    panel.appendChild(note);

    const resultsDiv = document.createElement('div');
    const spinner = document.createElement('div');
    spinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
    spinner.textContent = 'Loading DGIdb interactions…';
    resultsDiv.appendChild(spinner);
    panel.appendChild(resultsDiv);

    fetchDgidbInteractions(gene).then((interactions) => {
        resultsDiv.innerHTML = '';
        if (!interactions || interactions.length === 0) {
            resultsDiv.innerHTML = `<div style="font-size:0.85rem;color:#6b7280;">No DGIdb interactions found for ${escapeHtml(gene)}.</div>`;
            return;
        }
        // Deliberately NOT stashed into the AI-review extras: DGIdb aggregates
        // investigational/preclinical interaction claims, and that much
        // non-clinical drug data in the payload would dilute the clinical
        // sources the review is meant to weigh. The tab is for human browsing.
        const countEl = document.createElement('div');
        countEl.style.cssText = 'font-size:0.85rem;font-weight:600;margin-bottom:6px;';
        const approvedCount = interactions.filter((i) => i.approved).length;
        countEl.textContent = `${interactions.length} interaction claims (${approvedCount} with approved drugs), by interaction score`;
        resultsDiv.appendChild(countEl);

        const DGIDB_PREVIEW = 8;
        const buildRow = (i) => {
            const row = document.createElement('div');
            row.style.cssText = 'font-size:0.82rem;margin-bottom:4px;';
            const bits = [
                i.approved ? 'approved' : 'investigational',
                i.types.length ? i.types.join('/') : null,
                i.score ? `score ${i.score.toFixed(2)}` : null,
                i.sources.length ? `${i.sources.length} source${i.sources.length === 1 ? '' : 's'}` : null
            ].filter(Boolean);
            row.innerHTML = `<strong>${escapeHtml(i.drug)}</strong> <span style="color:#6b7280;display:inline">— ${escapeHtml(bits.join(' · '))}</span>`;
            return row;
        };
        interactions.slice(0, DGIDB_PREVIEW).forEach((i) => resultsDiv.appendChild(buildRow(i)));
        if (interactions.length > DGIDB_PREVIEW) {
            const more = document.createElement('details');
            const moreSum = document.createElement('summary');
            moreSum.style.cssText = 'font-size:0.82rem;color:#7f1d1d;cursor:pointer;padding:4px 2px;list-style:revert;';
            moreSum.textContent = `Show ${Math.min(interactions.length - DGIDB_PREVIEW, 25)} more…`;
            more.appendChild(moreSum);
            interactions.slice(DGIDB_PREVIEW, DGIDB_PREVIEW + 25).forEach((i) => more.appendChild(buildRow(i)));
            resultsDiv.appendChild(more);
        }
        const srcNote = document.createElement('div');
        srcNote.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
        srcNote.textContent = 'Source: DGIdb (aggregated from CIViC, CKB, DTC, and others). Interaction claims are not efficacy or approval evidence — verify before clinical use.';
        resultsDiv.appendChild(srcNote);
    }).catch((err) => {
        console.warn('DGIdb fetch failed', err);
        resultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">DGIdb unavailable.</div>';
    });
}

// Guidelines card. `getGene` is resolved at selection time (the variant mode's
// gene may arrive after render); results land in extras.guidelines.
function createGuidelinesCard({ container, tumorType, getGene, extras }) {
    const GUIDELINES_BASE = 'https://www.drdoubleb.com/guidelines';
    const guidelinesCard = document.createElement('div');
    guidelinesCard.className = 'card';
    const guidelinesTitle = document.createElement('h3');
    guidelinesTitle.textContent = 'Guidelines';
    applyCardTheme(guidelinesCard, 'Guidelines');
    guidelinesCard.appendChild(guidelinesTitle);

    const guidelinesContent = document.createElement('div');
    guidelinesContent.className = 'card-content';

    const guidelinesIntro = document.createElement('p');
    guidelinesIntro.style.cssText = 'font-size:0.85rem;color:#6b7280;margin-bottom:8px;';
    guidelinesIntro.textContent = 'Select a cancer type to retrieve guideline recommendations for this gene.';
    guidelinesContent.appendChild(guidelinesIntro);

    const dropdownRow = document.createElement('div');
    dropdownRow.style.cssText = 'display:flex;align-items:center;gap:8px;margin-bottom:10px;';

    const cancerSelect = document.createElement('select');
    cancerSelect.style.cssText = 'font-size:0.85rem;padding:4px 8px;border:1px solid #d1d5db;border-radius:4px;flex:1;max-width:320px;';

    const defaultOpt = document.createElement('option');
    defaultOpt.value = '';
    defaultOpt.textContent = 'Loading cancer types…';
    defaultOpt.disabled = true;
    defaultOpt.selected = true;
    cancerSelect.appendChild(defaultOpt);
    dropdownRow.appendChild(cancerSelect);
    guidelinesContent.appendChild(dropdownRow);

    const guidelinesResults = document.createElement('div');
    guidelinesContent.appendChild(guidelinesResults);

    guidelinesCard.appendChild(guidelinesContent);
    if (container) container.appendChild(guidelinesCard);

    (async () => {
        try {
            const resp = await fetch(`${GUIDELINES_BASE}/api/cancer-types.php`);
            if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
            const data = await resp.json();
            cancerSelect.innerHTML = '';
            const placeholder = document.createElement('option');
            placeholder.value = '';
            placeholder.textContent = `— Select cancer type (${data.count} available) —`;
            placeholder.disabled = true;
            placeholder.selected = true;
            cancerSelect.appendChild(placeholder);
            (data.cancer_types || []).forEach(ct => {
                const opt = document.createElement('option');
                opt.value = ct.name;
                opt.textContent = ct.name + (ct.record_count ? ` (${ct.record_count} records)` : '');
                cancerSelect.appendChild(opt);
            });
            if (tumorType) {
                const tumorLower = tumorType.toLowerCase().trim();
                const matched = (data.cancer_types || []).find(ct =>
                    (ct.aliases || []).some(a => a.toLowerCase() === tumorLower) ||
                    ct.name.toLowerCase() === tumorLower ||
                    ct.name.toLowerCase().includes(tumorLower) ||
                    tumorLower.includes(ct.name.toLowerCase())
                );
                if (matched) {
                    cancerSelect.value = matched.name;
                    cancerSelect.dispatchEvent(new Event('change'));
                }
            }
        } catch (err) {
            cancerSelect.innerHTML = '';
            const errOpt = document.createElement('option');
            errOpt.textContent = 'Failed to load cancer types';
            errOpt.disabled = true;
            errOpt.selected = true;
            cancerSelect.appendChild(errOpt);
        }
    })();

    cancerSelect.addEventListener('change', async () => {
        const selectedCancer = cancerSelect.value;
        if (!selectedCancer) return;
        const gene = getGene();
        if (!gene) {
            guidelinesResults.innerHTML = '<div style="font-size:0.85rem;color:#9ca3af;">No gene available for guideline lookup.</div>';
            return;
        }
        guidelinesResults.innerHTML = '<div style="font-size:0.85rem;color:#6b7280;padding:4px 0;">Loading guidelines…</div>';
        try {
            const params = new URLSearchParams({ cancer: selectedCancer, gene });
            const resp = await fetch(`${GUIDELINES_BASE}/api/search.php?${params}`);
            if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
            const data = await resp.json();

            extras.guidelines = {
                cancer_type: selectedCancer,
                gene,
                query: data.query,
                count: data.count,
                results: data.results
            };

            guidelinesResults.innerHTML = '';

            if (!data.results || data.results.length === 0) {
                const noResults = document.createElement('div');
                noResults.style.cssText = 'font-size:0.85rem;color:#9ca3af;';
                noResults.textContent = `No guideline records found for ${gene} in ${selectedCancer}.`;
                guidelinesResults.appendChild(noResults);
                return;
            }

            const countEl = document.createElement('div');
            countEl.style.cssText = 'font-size:0.85rem;font-weight:600;color:#3f6212;margin-bottom:8px;';
            countEl.textContent = `${data.count} guideline record${data.count !== 1 ? 's' : ''} for ${gene} in ${selectedCancer}`;
            guidelinesResults.appendChild(countEl);

            const renderKV = (obj, kvContainer, depth) => {
                Object.entries(obj).forEach(([key, val]) => {
                    if (val === null || val === undefined || val === '' || (Array.isArray(val) && val.length === 0) || (typeof val === 'object' && !Array.isArray(val) && Object.keys(val).length === 0)) return;
                    const fmtKey = key.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase());
                    if (typeof val === 'object' && !Array.isArray(val)) {
                        const subTitle = document.createElement('div');
                        subTitle.style.cssText = `padding-left:${depth * 12}px;font-weight:600;color:#374151;margin-top:3px;`;
                        subTitle.textContent = fmtKey + ':';
                        kvContainer.appendChild(subTitle);
                        renderKV(val, kvContainer, depth + 1);
                    } else if (Array.isArray(val) && val.some(v => v !== null && typeof v === 'object')) {
                        // Array of objects — render each item as a nested block
                        const subTitle = document.createElement('div');
                        subTitle.style.cssText = `padding-left:${depth * 12}px;font-weight:600;color:#374151;margin-top:3px;`;
                        subTitle.textContent = fmtKey + ':';
                        kvContainer.appendChild(subTitle);
                        val.forEach(item => {
                            if (item !== null && typeof item === 'object') {
                                renderKV(item, kvContainer, depth + 1);
                            } else if (item !== null && item !== '') {
                                const row = document.createElement('div');
                                row.style.cssText = `padding-left:${(depth + 1) * 12}px;margin:2px 0;color:#1f2937;`;
                                row.textContent = String(item);
                                kvContainer.appendChild(row);
                            }
                        });
                    } else {
                        const row = document.createElement('div');
                        row.style.cssText = `padding-left:${depth * 12}px;margin:2px 0;`;
                        const labelEl = document.createElement('span');
                        labelEl.style.cssText = 'font-weight:600;color:#374151;';
                        labelEl.textContent = fmtKey + ': ';
                        const valEl = document.createElement('span');
                        valEl.style.cssText = 'color:#1f2937;';
                        valEl.textContent = Array.isArray(val) ? val.filter(v => v !== null && v !== '').join(', ') : String(val);
                        row.appendChild(labelEl);
                        row.appendChild(valEl);
                        kvContainer.appendChild(row);
                    }
                });
            };

            const renderSection = (title, obj, sectionContainer) => {
                if (!obj || typeof obj !== 'object' || Object.keys(obj).length === 0) return;
                const sectionTitle = document.createElement('div');
                sectionTitle.style.cssText = 'font-weight:700;color:#166534;margin:6px 0 2px;font-size:0.79rem;text-transform:uppercase;letter-spacing:0.04em;border-top:1px solid #bbf7d0;padding-top:5px;';
                sectionTitle.textContent = title;
                sectionContainer.appendChild(sectionTitle);
                renderKV(obj, sectionContainer, 0);
            };

            data.results.forEach((record, idx) => {
                const recordEl = document.createElement('div');
                recordEl.style.cssText = 'margin-bottom:8px;padding:8px;background:#f0fdf4;border:1px solid #bbf7d0;border-radius:4px;font-size:0.82rem;';
                const headerEl = document.createElement('div');
                headerEl.style.cssText = 'font-weight:700;color:#166534;margin-bottom:4px;';
                const markerDisplay = (record.biomarker && (record.biomarker.display_name || record.biomarker.symbol)) || `Record ${idx + 1}`;
                const tumorDisplay = (record.tumor && (record.tumor.name || record.tumor.subtype)) || selectedCancer;
                headerEl.textContent = `${markerDisplay} — ${tumorDisplay}`;
                recordEl.appendChild(headerEl);

                const buildKVRow = (label, value) => {
                    if (!value) return;
                    const row = document.createElement('div');
                    row.style.cssText = 'margin-bottom:3px;';
                    const lbl = document.createElement('span');
                    lbl.style.cssText = 'font-weight:600;';
                    lbl.textContent = label + ': ';
                    row.appendChild(lbl);
                    row.appendChild(document.createTextNode(value));
                    recordEl.appendChild(row);
                };

                if (Array.isArray(record.therapy) && record.therapy.length > 0) {
                    buildKVRow('Recommended therapy', record.therapy.map(t => t.name).filter(Boolean).join(', '));
                    const cat = record.therapy.map(t => t.evidence_or_category).filter(Boolean).join(', ');
                    if (cat) buildKVRow('Category', cat);
                    const setting = record.therapy.map(t => t.setting).filter(Boolean).join(', ');
                    if (setting) buildKVRow('Therapy setting', setting);
                }
                if (record.testing) {
                    const te = record.testing;
                    if (te.recommended) buildKVRow('Recommended test', te.recommended);
                    if (Array.isArray(te.methods) && te.methods.length > 0) {
                        buildKVRow('Method', te.methods.map(m => m.method).filter(Boolean).join(', '));
                    }
                }
                if (record.clinical_significance && record.clinical_significance.summary) {
                    buildKVRow('Clinical significance', record.clinical_significance.summary);
                }

                const detailsEl = document.createElement('details');
                detailsEl.style.cssText = 'margin-top:6px;';
                const detailsSummary = document.createElement('summary');
                detailsSummary.style.cssText = 'font-size:0.80rem;color:#15803d;cursor:pointer;padding:2px 0;list-style:revert;';
                detailsSummary.textContent = 'Full record details';
                detailsEl.appendChild(detailsSummary);
                const detailsBody = document.createElement('div');
                detailsBody.style.cssText = 'font-size:0.79rem;padding:4px 2px;margin-top:4px;max-height:350px;overflow-y:auto;line-height:1.6;';
                if (record.id) {
                    const idRow = document.createElement('div');
                    idRow.style.cssText = 'font-size:0.74rem;color:#9ca3af;margin-bottom:2px;';
                    idRow.textContent = `Record ID: ${record.id}`;
                    detailsBody.appendChild(idRow);
                }
                const sectionDefs = [['Tumor', record.tumor], ['Biomarker', record.biomarker], ['Clinical Significance', record.clinical_significance], ['Testing', record.testing], ['Therapy', record.therapy], ['Eligibility Context', record.eligibility_context], ['Interpretive States', record.interpretive_states], ['Guideline Source', record.guideline_metadata]];
                sectionDefs.forEach(([title, obj]) => renderSection(title, obj, detailsBody));
                const skipKeys = new Set(['id', 'tumor', 'biomarker', 'clinical_significance', 'testing', 'therapy', 'eligibility_context', 'interpretive_states', 'guideline_metadata', 'dataset_file', 'dataset_record_index', 'dataset_name']);
                Object.keys(record).filter(k => !skipKeys.has(k)).forEach(k => {
                    const val = record[k];
                    if (val && typeof val === 'object') {
                        renderSection(k.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase()), val, detailsBody);
                    } else if (val !== null && val !== undefined && val !== '') {
                        const row = document.createElement('div');
                        row.style.cssText = 'margin:2px 0;';
                        const labelEl = document.createElement('span');
                        labelEl.style.cssText = 'font-weight:600;color:#374151;';
                        labelEl.textContent = k.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase()) + ': ';
                        row.appendChild(labelEl);
                        row.appendChild(document.createTextNode(String(val)));
                        detailsBody.appendChild(row);
                    }
                });
                detailsEl.appendChild(detailsBody);
                recordEl.appendChild(detailsEl);
                guidelinesResults.appendChild(recordEl);
            });

            const sourceNote = document.createElement('div');
            sourceNote.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:6px;';
            sourceNote.textContent = 'Source: drdoubleb.com/guidelines. For reference only — verify against current published guidelines.';
            guidelinesResults.appendChild(sourceNote);
        } catch (err) {
            guidelinesResults.innerHTML = `<div style="font-size:0.85rem;color:#9ca3af;">Guidelines data unavailable: ${escapeHtml(err.message)}</div>`;
            extras.guidelines = { error: err.message, cancer_type: selectedCancer, gene };
        }
    });

    return guidelinesCard;
}

const OPENROUTER_MODEL_OPTIONS = [
    'openai/gpt-6-luna',
    'openai/gpt-5-mini',
    'openai/gpt-5-nano',
    'openai/gpt-oss-120b',
    'anthropic/claude-haiku-5.5',
    'google/gemini-2.5-flash-lite',
    'google/gemini-3.1-flash-lite',
    'deepseek/deepseek-v4-flash',
    'deepseek/deepseek-v4-pro',
    'qwen/qwen3.7-flash',
    'minimax/minimax-m2.7',
    'nvidia/nemotron-3-super-120b-a12b:free'
];

// A failed review request, with `kind` saying which way it failed: 'cancelled'
// (the reader stopped it), 'timeout' (the page's own deadline), 'network' (the
// connection broke) or 'server' (the server answered, and the answer is not a
// review).
function aiReviewError(kind, message) {
    const err = new Error(message);
    err.kind = kind;
    return err;
}

// "1:05" for the running clock; "65 s" / "1 min 5 s" in a sentence.
function aiReviewClock(ms) {
    const total = Math.max(0, Math.floor(ms / 1000));
    return `${Math.floor(total / 60)}:${String(total % 60).padStart(2, '0')}`;
}
function aiReviewDuration(ms) {
    const total = Math.max(0, Math.round(ms / 1000));
    if (total < 60) return `${total} s`;
    const seconds = total % 60;
    return seconds ? `${Math.floor(total / 60)} min ${seconds} s` : `${Math.floor(total / 60)} min`;
}

// The model's time limit on the server (TIMING.upstreamBudgetMs in
// api/ai-review.js), for telling the reader how long a wait can be.
const AI_REVIEW_SERVER_BUDGET_MS = 290000;
const AI_REVIEW_SLOW_ADVICE = 'Try a faster model or a variant with less supporting data, or use "Copy prompt" to run the review in your own LLM.';

/*
 * Ask the server for a review. `extra.signal` cancels the request.
 *
 * This keeps its own deadline instead of going through fetchWithTimeout, whose
 * deadline ends when the headers arrive. On a long review the server starts its
 * response early and sends whitespace until the result is ready (see
 * keepConnectionAlive in api/ai-review.js), so the headers can arrive minutes
 * before the review, and the status can read 200 for a review that then fails:
 * the outcome is whatever the body says.
 */
async function fetchAiReview(context, model, extra = {}) {
    const endpoint = getConfiguredApiEndpoint('AI_REVIEW_API_ENDPOINT', '/api/ai-review');
    const payload = { model, context };
    // Optional bring-your-own OpenRouter key and Cloudflare Turnstile token. Both are
    // omitted when empty so the backend uses the owner key / skips verification.
    if (extra.apiKey) payload.openrouter_api_key = extra.apiKey;
    if (extra.turnstileToken) payload.turnstile_token = extra.turnstileToken;

    const timeoutMs = API_TIMEOUT_MS.aiReview;
    const outer = extra.signal;
    const controller = new AbortController();
    let timedOut = false;
    const timer = setTimeout(() => { timedOut = true; controller.abort(); }, timeoutMs);
    const cancel = () => controller.abort();
    if (outer) {
        if (outer.aborted) controller.abort();
        else outer.addEventListener('abort', cancel, { once: true });
    }
    const startedAt = Date.now();
    let res;
    let text;
    try {
        res = await fetch(endpoint, {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify(payload),
            signal: controller.signal
        });
        text = await res.text();
    } catch (err) {
        if (outer && outer.aborted) throw aiReviewError('cancelled', 'The review was cancelled.');
        if (timedOut) {
            throw aiReviewError('timeout', `No answer after ${aiReviewDuration(timeoutMs)}. The server answers, or reports its own time limit, sooner than that, so the connection was probably lost. Run the review again.`);
        }
        const elapsedMs = Date.now() - startedAt;
        const reason = err && err.message ? ` (${err.message})` : '';
        if (elapsedMs < 2000) {
            throw aiReviewError('network', `The review service could not be reached${reason}. Check the connection and run the review again.`);
        }
        // Where the page and the server are on different sites, the platform's
        // own time-limit page carries no CORS header, so the browser reports
        // it as a failed request, not as a 504.
        if (elapsedMs >= AI_REVIEW_SERVER_BUDGET_MS) {
            throw aiReviewError('network', `The connection closed after ${aiReviewDuration(elapsedMs)}, the server's time limit for a review, so the model did not finish in time. ${AI_REVIEW_SLOW_ADVICE}`);
        }
        throw aiReviewError('network', `The connection to the review service was lost after ${aiReviewDuration(elapsedMs)}${reason}. Run the review again.`);
    } finally {
        clearTimeout(timer);
        if (outer) outer.removeEventListener('abort', cancel);
    }

    let data = null;
    try { data = JSON.parse(text); } catch { /* an error page, or a response cut short */ }
    if (data && typeof data === 'object' && data.error) {
        throw aiReviewError('server', `${data.error}${data.detail ? `: ${data.detail}` : ''}`);
    }
    if (res.status === 504) {
        // The platform's own page: the function was stopped at its time limit
        // before the handler could report the model's timeout itself.
        throw aiReviewError('server', `The server's time limit for a review ran out before the model finished. ${AI_REVIEW_SLOW_ADVICE}`);
    }
    if (!res.ok) throw aiReviewError('server', `AI review request failed (${res.status})`);
    if (!data || typeof data !== 'object' || !data.review) {
        // A response that was started and then ended with nothing in it: the
        // function was stopped, or the connection was closed, part-way.
        const elapsedMs = Date.now() - startedAt;
        throw aiReviewError('server', elapsedMs >= AI_REVIEW_SERVER_BUDGET_MS
            ? `The server's time limit for a review ran out before the model finished. ${AI_REVIEW_SLOW_ADVICE}`
            : `The server ended its response after ${aiReviewDuration(elapsedMs)} without sending a review. Run the review again.`);
    }
    return data;
}

// Fetch the fully assembled prompt from the backend without calling any model.
// Powers the "Copy prompt" button so users can paste it into their own LLM.
async function fetchAiReviewPrompt(context, model) {
    const endpoint = getConfiguredApiEndpoint('AI_REVIEW_API_ENDPOINT', '/api/ai-review');
    const res = await fetchWithTimeout(endpoint, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ model, context, mode: 'prompt' })
    }, API_TIMEOUT_MS.aiReviewPrompt);
    const data = await res.json().catch(() => ({}));
    if (!res.ok || data?.error) {
        throw new Error(data?.error || `Prompt request failed (${res.status})`);
    }
    return data.prompt || '';
}

/*
 * What a running review shows in `targetEl`: what it is waiting for, a clock,
 * and a button to stop it. Returns the run's handle:
 *   signal          aborted when the reader cancels, or when another search has
 *                   replaced this one and nothing is waiting for the answer
 *   waitingFor(m)   the context is gathered: from now on the wait is for model m
 *   elapsedMs()     how long the run has taken so far
 *   requestMs()     how long the model has been given (0 before waitingFor)
 *   stop()          the run is over: stop the clock
 */
function showAiReviewProgress(targetEl, gatheringText, isCurrentSearch = () => true) {
    const controller = new AbortController();
    const startedAt = Date.now();
    let requestStartedAt = null;

    targetEl.innerHTML = '';
    const box = document.createElement('div');
    box.className = 'ai-review-loading ai-review-progress';
    const text = document.createElement('div');
    text.className = 'ai-review-progress-text';
    // Announced when it changes. The clock sits outside it, or a screen reader
    // would read out every second.
    const status = document.createElement('div');
    status.setAttribute('role', 'status');
    status.textContent = gatheringText;
    const note = document.createElement('div');
    note.className = 'ai-review-progress-note';
    note.hidden = true;
    text.append(status, note);
    const clock = document.createElement('div');
    clock.className = 'ai-review-progress-clock';
    clock.textContent = aiReviewClock(0);
    const cancelButton = document.createElement('button');
    cancelButton.type = 'button';
    cancelButton.className = 'ai-review-cancel-btn';
    cancelButton.textContent = 'Cancel';
    cancelButton.addEventListener('click', () => {
        cancelButton.disabled = true;
        controller.abort();
    });
    // The clock and the button stay together when the box wraps on a phone.
    const actions = document.createElement('div');
    actions.className = 'ai-review-progress-actions';
    actions.append(clock, cancelButton);
    box.append(text, actions);
    targetEl.appendChild(box);

    const ticker = setInterval(() => {
        if (!isCurrentSearch()) {
            controller.abort();
            return;
        }
        clock.textContent = aiReviewClock(Date.now() - startedAt);
    }, 1000);

    return {
        signal: controller.signal,
        waitingFor(model) {
            requestStartedAt = Date.now();
            status.textContent = `Waiting for ${model}…`;
            note.textContent = `A reasoning model working through a lot of supporting data can take several minutes. The server gives it up to ${aiReviewDuration(AI_REVIEW_SERVER_BUDGET_MS)}.`;
            note.hidden = false;
        },
        elapsedMs: () => Date.now() - startedAt,
        requestMs: () => (requestStartedAt === null ? 0 : Date.now() - requestStartedAt),
        stop: () => clearInterval(ticker)
    };
}

// One line under a finished review: how long the model took and how much it
// read and wrote, which is what decides how long a review takes. `usage` is
// OpenRouter's usage object, passed on by the server; any part of it may be
// missing.
function aiReviewRunSummary({ model, requestMs, usage }) {
    const count = value => (Number.isFinite(value) && value >= 0 ? Math.round(value).toLocaleString('en-US') : '');
    const parts = [`${model || 'The model'} answered in ${aiReviewDuration(requestMs)}`];
    const read = count(usage?.prompt_tokens);
    const written = count(usage?.completion_tokens);
    const reasoning = count(usage?.completion_tokens_details?.reasoning_tokens);
    if (read) parts.push(`${read} tokens read`);
    if (written) parts.push(`${written} written${reasoning && reasoning !== '0' ? ` (${reasoning} of them reasoning)` : ''}`);
    return `${parts.join(' · ')}.`;
}

// sessionStorage helpers for the optional BYO OpenRouter key. Stored only for the
// current tab (cleared when it closes) so returning users don't re-paste each lookup.
const AI_REVIEW_KEY_STORAGE = 'aiReviewOpenRouterKey';
function getStoredUserKey() {
    try { return sessionStorage.getItem(AI_REVIEW_KEY_STORAGE) || ''; } catch { return ''; }
}
function setStoredUserKey(value) {
    try {
        if (value) sessionStorage.setItem(AI_REVIEW_KEY_STORAGE, value);
        else sessionStorage.removeItem(AI_REVIEW_KEY_STORAGE);
    } catch { /* storage unavailable — ignore */ }
}

// Lazily load the Cloudflare Turnstile script, only when a site key is configured.
let _turnstileScriptPromise = null;
function loadTurnstileScript() {
    if (window.turnstile) return Promise.resolve();
    if (_turnstileScriptPromise) return _turnstileScriptPromise;
    _turnstileScriptPromise = new Promise((resolve, reject) => {
        const s = document.createElement('script');
        s.src = 'https://challenges.cloudflare.com/turnstile/v0/api.js?render=explicit';
        s.async = true;
        s.defer = true;
        s.onload = () => resolve();
        s.onerror = () => reject(new Error('Failed to load Turnstile'));
        document.head.appendChild(s);
    });
    return _turnstileScriptPromise;
}

// Build the shared "Optional AI Review" card. Both the gene-only and full-variant
// flows use this so the model picker, notes, BYO-key field, copy-prompt button,
// Turnstile widget, context inspector, and run handler are defined once.
// `buildContext` is an async callback returning the context object to send.
function createAiReviewCard({ container, idSuffix, introText, loadingText, buildContext, isCurrentSearch = () => true }) {
    const aiCard = document.createElement('div');
    aiCard.className = 'card ai-review-card';
    aiCard.setAttribute('data-card', 'optional-ai-review'); // mirrors applyCardTheme()
    const aiTitle = document.createElement('h3');
    aiTitle.textContent = 'Optional AI Review';
    aiCard.appendChild(aiTitle);

    const aiContent = document.createElement('div');
    aiContent.className = 'card-content ai-review-content';

    const aiIntro = document.createElement('p');
    aiIntro.className = 'ai-review-intro';
    aiIntro.textContent = introText;
    aiContent.appendChild(aiIntro);

    const controls = document.createElement('div');
    controls.className = 'ai-review-controls';

    const modelLabel = document.createElement('label');
    modelLabel.textContent = 'Model';
    modelLabel.setAttribute('for', `aiReviewModelSelect${idSuffix}`);
    controls.appendChild(modelLabel);

    const modelSelect = document.createElement('select');
    modelSelect.id = `aiReviewModelSelect${idSuffix}`;
    OPENROUTER_MODEL_OPTIONS.forEach((modelName) => {
        const opt = document.createElement('option');
        opt.value = modelName;
        opt.textContent = modelName;
        modelSelect.appendChild(opt);
    });
    controls.appendChild(modelSelect);

    const runButton = document.createElement('button');
    runButton.type = 'button';
    runButton.textContent = 'Run AI review';
    controls.appendChild(runButton);

    const copyPromptButton = document.createElement('button');
    copyPromptButton.type = 'button';
    copyPromptButton.className = 'ai-review-secondary-btn';
    copyPromptButton.textContent = 'Copy prompt';
    copyPromptButton.title = 'Copy the exact prompt so you can paste it into your own LLM';
    controls.appendChild(copyPromptButton);

    aiContent.appendChild(controls);

    const notesWrap = document.createElement('div');
    notesWrap.className = 'ai-review-notes';
    const notesLabel = document.createElement('label');
    notesLabel.setAttribute('for', `aiReviewNotes${idSuffix}`);
    notesLabel.textContent = 'Any additional notes for AI review';
    notesWrap.appendChild(notesLabel);
    const notesInput = document.createElement('textarea');
    notesInput.id = `aiReviewNotes${idSuffix}`;
    notesInput.rows = 3;
    notesInput.placeholder = 'Optional — extra clinical context, prior therapies, specific questions, etc.';
    notesWrap.appendChild(notesInput);
    aiContent.appendChild(notesWrap);

    // Optional bring-your-own OpenRouter key (collapsed by default).
    const keyDetails = document.createElement('details');
    keyDetails.className = 'ai-review-key';
    const keySummary = document.createElement('summary');
    keySummary.textContent = 'Use your own OpenRouter API key (optional)';
    keyDetails.appendChild(keySummary);
    const keyRow = document.createElement('div');
    keyRow.className = 'ai-review-key-row';
    const keyInput = document.createElement('input');
    keyInput.type = 'password';
    keyInput.id = `aiReviewKey${idSuffix}`;
    keyInput.autocomplete = 'off';
    keyInput.placeholder = 'sk-or-...';
    keyInput.value = getStoredUserKey();
    keyRow.appendChild(keyInput);
    const rememberWrap = document.createElement('label');
    rememberWrap.className = 'ai-review-key-remember';
    const rememberChk = document.createElement('input');
    rememberChk.type = 'checkbox';
    rememberChk.checked = Boolean(getStoredUserKey());
    rememberWrap.appendChild(rememberChk);
    rememberWrap.appendChild(document.createTextNode(' Remember in this tab'));
    keyRow.appendChild(rememberWrap);
    keyDetails.appendChild(keyRow);
    const keyNote = document.createElement('div');
    keyNote.className = 'ai-review-key-note';
    keyNote.textContent = 'Your key is sent only with your own review request and, if remembered, stored only in this browser tab (cleared when it closes). Requests using your own key are not rate-limited by this site.';
    keyDetails.appendChild(keyNote);
    if (getStoredUserKey()) keyDetails.open = true;
    aiContent.appendChild(keyDetails);

    // Turnstile widget mount point — only used when a site key is configured.
    const turnstileHost = document.createElement('div');
    turnstileHost.className = 'ai-review-turnstile';
    aiContent.appendChild(turnstileHost);
    let currentTurnstileToken = '';
    let turnstileWidgetId = null;
    if (window.TURNSTILE_SITE_KEY) {
        loadTurnstileScript().then(() => {
            if (!window.turnstile) return;
            try {
                turnstileWidgetId = window.turnstile.render(turnstileHost, {
                    sitekey: window.TURNSTILE_SITE_KEY,
                    callback: (token) => { currentTurnstileToken = token; },
                    'expired-callback': () => { currentTurnstileToken = ''; },
                    'error-callback': () => { currentTurnstileToken = ''; }
                });
            } catch { /* rendering failed — treat as no challenge */ }
        }).catch(() => { /* script blocked — backend skips when no secret set */ });
    }

    const aiContextInspector = document.createElement('details');
    aiContextInspector.style.cssText = 'margin:6px 0 2px;font-size:0.80rem;';
    const aiContextInspectorSummary = document.createElement('summary');
    aiContextInspectorSummary.style.cssText = 'cursor:pointer;color:#9ca3af;padding:2px 0;list-style:revert;font-size:0.79rem;';
    aiContextInspectorSummary.textContent = 'Context sent to AI (populated after run)';
    aiContextInspector.appendChild(aiContextInspectorSummary);
    const aiContextPre = document.createElement('pre');
    aiContextPre.style.cssText = 'font-size:0.73rem;white-space:pre-wrap;word-break:break-word;background:#f8fafc;border:1px solid #e5e7eb;padding:8px;border-radius:4px;margin-top:4px;max-height:400px;overflow-y:auto;color:#374151;';
    aiContextPre.textContent = 'Run AI review to populate this section.';
    aiContextInspector.appendChild(aiContextPre);
    aiContent.appendChild(aiContextInspector);

    // Collapsible prompt output — filled by "Copy prompt" and shown for manual copy
    // when the clipboard API is unavailable/blocked.
    const promptDetails = document.createElement('details');
    promptDetails.className = 'ai-review-prompt-view';
    promptDetails.style.cssText = 'margin:2px 0;font-size:0.80rem;';
    const promptSummary = document.createElement('summary');
    promptSummary.style.cssText = 'cursor:pointer;color:#9ca3af;padding:2px 0;font-size:0.79rem;';
    promptSummary.textContent = 'Full prompt (for your own LLM)';
    promptDetails.appendChild(promptSummary);
    const promptTextarea = document.createElement('textarea');
    promptTextarea.readOnly = true;
    promptTextarea.rows = 8;
    promptTextarea.style.cssText = 'width:100%;box-sizing:border-box;font:inherit;font-size:0.73rem;line-height:1.4;background:#f8fafc;border:1px solid #e5e7eb;border-radius:4px;padding:8px;margin-top:4px;color:#374151;';
    promptTextarea.placeholder = 'Click "Copy prompt" to populate.';
    promptDetails.appendChild(promptTextarea);
    aiContent.appendChild(promptDetails);

    const aiOutput = document.createElement('div');
    aiOutput.className = 'ai-review-output';
    aiContent.appendChild(aiOutput);
    aiCard.appendChild(aiContent);
    if (container) container.appendChild(aiCard);

    const persistKey = () => {
        const key = (keyInput.value || '').trim();
        if (rememberChk.checked && key) setStoredUserKey(key);
        else setStoredUserKey('');
    };

    copyPromptButton.addEventListener('click', async () => {
        if (!isCurrentSearch()) return;
        copyPromptButton.disabled = true;
        const prev = copyPromptButton.textContent;
        copyPromptButton.textContent = 'Building…';
        try {
            const aiContext = await buildContext((notesInput.value || '').trim());
            if (!isCurrentSearch()) return;
            aiContextPre.textContent = JSON.stringify(aiContext, null, 2);
            aiContextInspectorSummary.textContent = 'Context sent to AI';
            const prompt = await fetchAiReviewPrompt(aiContext, modelSelect.value);
            if (!isCurrentSearch()) return;
            promptTextarea.value = prompt;
            let copied = false;
            try {
                await navigator.clipboard.writeText(prompt);
                copied = true;
            } catch { /* clipboard blocked — fall back to manual copy below */ }
            if (copied) {
                copyPromptButton.textContent = 'Copied!';
            } else {
                promptDetails.open = true;
                promptTextarea.focus();
                promptTextarea.select();
                copyPromptButton.textContent = 'Copy from box below';
            }
        } catch (err) {
            if (!isCurrentSearch()) return;
            copyPromptButton.textContent = 'Prompt failed';
            promptDetails.open = true;
            promptTextarea.value = `Unable to build prompt: ${err.message}`;
        } finally {
            setTimeout(() => { copyPromptButton.textContent = prev; }, 2000);
            copyPromptButton.disabled = false;
        }
    });

    runButton.addEventListener('click', async () => {
        if (!isCurrentSearch()) return;
        runButton.disabled = true;
        const previousText = runButton.textContent;
        runButton.textContent = 'Running…';
        const run = showAiReviewProgress(aiOutput, loadingText, isCurrentSearch);
        // Rejects when the run is cancelled, so that a wait that cannot itself
        // be interrupted (gathering the context) still ends at once.
        const cancelled = new Promise((_, reject) => {
            run.signal.addEventListener('abort', () => reject(aiReviewError('cancelled', 'The review was cancelled.')), { once: true });
        });
        cancelled.catch(() => {});
        let tokenSent = false;
        try {
            const userKey = (keyInput.value || '').trim();
            persistKey();
            // Require a Turnstile token only when a site key is configured and the user
            // is spending the owner key (BYO-key requests bypass the challenge).
            let turnstileToken = '';
            if (window.TURNSTILE_SITE_KEY && !userKey) {
                turnstileToken = currentTurnstileToken;
                if (!turnstileToken) throw new Error('Please complete the verification challenge above, then run again.');
            }
            const aiContext = await Promise.race([buildContext((notesInput.value || '').trim()), cancelled]);
            if (!isCurrentSearch()) return;
            aiContextPre.textContent = JSON.stringify(aiContext, null, 2);
            aiContextInspectorSummary.textContent = 'Context sent to AI';
            const model = modelSelect.value;
            run.waitingFor(model);
            tokenSent = Boolean(turnstileToken);
            const data = await fetchAiReview(aiContext, model, {
                apiKey: userKey || undefined,
                turnstileToken: turnstileToken || undefined,
                signal: run.signal
            });
            if (!isCurrentSearch()) return;
            const requestMs = run.requestMs();
            renderAiReview(data.review, aiOutput);
            for (const omission of data.context_omissions || []) {
                appendEvidenceText(aiOutput, `Prompt size limit reached. The review omitted ${omission.records_omitted} openFDA label records.`);
            }
            const runNote = document.createElement('div');
            runNote.className = 'ai-review-run-note';
            runNote.textContent = aiReviewRunSummary({ model: data.model || model, requestMs, usage: data.usage });
            aiOutput.appendChild(runNote);
        } catch (err) {
            if (!isCurrentSearch()) return;
            aiOutput.innerHTML = '';
            const errorEl = document.createElement('div');
            if (err.kind === 'cancelled') {
                // Stopping the wait does not stop the model: the server is
                // not told that the reader has gone, so it waits for the
                // completion as before and the run is billed like any other.
                errorEl.className = 'ai-review-empty';
                errorEl.textContent = run.requestMs()
                    ? `Review cancelled after ${aiReviewDuration(run.elapsedMs())}. The request had already been sent, so the model may still complete it, and that run is still billed.`
                    : 'Review cancelled.';
            } else {
                errorEl.className = 'ai-review-error';
                errorEl.textContent = `AI review unavailable: ${err.message}`;
            }
            aiOutput.appendChild(errorEl);
        } finally {
            run.stop();
            // Turnstile tokens are single-use, and the server spends one whether
            // or not the review then succeeds: reset so the next run gets a fresh one.
            if (tokenSent && window.turnstile && turnstileWidgetId != null) {
                try { window.turnstile.reset(turnstileWidgetId); } catch { /* ignore */ }
                currentTurnstileToken = '';
            }
            runButton.disabled = false;
            runButton.textContent = previousText;
        }
    });

    return aiCard;
}

function appendListOrEmpty(parent, values, emptyText) {
    if (!Array.isArray(values) || values.length === 0) {
        const empty = document.createElement('div');
        empty.className = 'ai-review-empty';
        empty.textContent = emptyText;
        parent.appendChild(empty);
        return;
    }
    const ul = document.createElement('ul');
    ul.className = 'ai-review-list';
    values.forEach((value) => {
        const li = document.createElement('li');
        if (value && typeof value === 'object') {
            const title = value.drug || value.therapy || value.nct_id || value.nctId || value.title || value.intervention || 'Item';
            const bits = [
                value.indication,
                value.tumor_type,
                value.biomarker_context,
                value.phase,
                value.intervention,
                value.relevance,
                value.evidence
            ].filter(Boolean);
            const href = safeUrl(value.url);
            if (href) {
                const a = document.createElement('a');
                a.href = href;
                a.target = '_blank';
                a.rel = 'noopener noreferrer';
                a.textContent = title;
                li.appendChild(a);
            } else {
                const strong = document.createElement('strong');
                strong.textContent = title;
                li.appendChild(strong);
            }
            if (bits.length) li.appendChild(document.createTextNode(` — ${bits.join(' · ')}`));
        } else {
            li.textContent = String(value);
        }
        ul.appendChild(li);
    });
    parent.appendChild(ul);
}

function appendAiReviewAssessments(parent, review) {
    const germline = review?.germline_pathogenicity;
    const somatic = review?.somatic_oncogenicity;
    const clinical = review?.clinical_significance;
    const clinicalLabel = clinical?.tier
        ? [clinical.tier, clinical.evidence_level && `Level ${clinical.evidence_level}`].filter(Boolean).join(' · ')
        : clinical?.status === 'insufficient_disease_context' ? 'Insufficient disease context' : 'Insufficient evidence';
    const assessments = germline || somatic || clinical ? [
        ['Germline pathogenicity', germline?.classification, germline?.condition, germline?.rationale],
        ['Somatic oncogenicity', somatic?.classification, '', somatic?.rationale],
        ['Tumor-specific clinical significance', clinicalLabel, clinical?.tumor_type, clinical?.rationale]
    ] : [
        ['Pathogenicity (legacy review)', review?.pathogenicity],
        ['Clinical significance (legacy review)', review?.amp_tier, '', review?.amp_tier_rationale]
    ];
    const sections = document.createElement('dl');
    sections.className = 'ai-review-assessments';
    for (const [label, result, condition, rationale] of assessments) {
        const section = document.createElement('div');
        const title = document.createElement('dt');
        title.textContent = label;
        const details = document.createElement('dd');
        const value = document.createElement('strong');
        value.textContent = [result || 'Insufficient evidence', condition].filter(Boolean).join(' · ');
        details.appendChild(value);
        if (rationale) appendEvidenceText(details, rationale);
        section.append(title, details);
        sections.appendChild(section);
    }
    parent.appendChild(sections);
}

// ── ClinGen/CGC/VICC oncogenicity evidence under the AI review ─────────────
// The somatic oncogenicity SOP (Horak et al. 2022, PMID 35101336) scores a
// variant by adding the points of the evidence criteria it meets. The review
// names the criteria; the backend scores them (api/_oncogenicity-criteria.js
// decides what counts and for how many points) and this draws the result: the
// SOP's table with the applied criteria marked, and the total on the scale of
// classification ranges.
//
// The layout follows the SOP's overview figure, which is captioned "not all
// criteria are listed": it leaves out OM1, OM2 and OP2. They are drawn here too,
// because a review may apply them and the marked cells have to add up to the
// marked total. Cell texts are the figure's own, or the criterion's wording
// shortened where the figure has none.
//
// Each criterion's column (direction and strength) and row are repeated from
// the backend table, since a classic script cannot import it;
// tests/ai-review-oncogenicity.test.js fails when the two disagree.
//
// The markup is built from divs, not spans: the stylesheet turns every span
// inside a card into a block with a bottom margin.
const ONCOGENICITY_STRENGTH_POINTS = { 'Very Strong': 8, Strong: 4, Moderate: 2, Supporting: 1 };
const ONCOGENICITY_TABLE_COLUMNS = [
    { direction: 'benign', strength: 'Very Strong' },
    { direction: 'benign', strength: 'Strong' },
    { direction: 'benign', strength: 'Supporting' },
    { direction: 'oncogenic', strength: 'Supporting' },
    { direction: 'oncogenic', strength: 'Moderate' },
    { direction: 'oncogenic', strength: 'Strong' },
    { direction: 'oncogenic', strength: 'Very Strong' }
];
const ONCOGENICITY_TABLE_ROWS = ['Population Data', 'Functional Data', 'Predictive Data', 'Cancer Hotspots', 'Computational Evidence', 'Tumor Type'];
const ONCOGENICITY_TABLE_CRITERIA = [
    { code: 'SBVS1', row: 'Population Data', direction: 'benign', strength: 'Very Strong', text: 'MAF is >5%' },
    { code: 'SBS1', row: 'Population Data', direction: 'benign', strength: 'Strong', text: 'MAF is >1%' },
    { code: 'OP4', row: 'Population Data', direction: 'oncogenic', strength: 'Supporting', text: 'Absent in population databases' },
    { code: 'SBS2', row: 'Functional Data', direction: 'benign', strength: 'Strong', text: 'Well-established functional studies show no oncogenic effects' },
    { code: 'OM1', row: 'Functional Data', direction: 'oncogenic', strength: 'Moderate', text: 'Critical and well-established part of a functional domain' },
    { code: 'OS2', row: 'Functional Data', direction: 'oncogenic', strength: 'Strong', text: 'Well-established functional studies supportive of an oncogenic effect' },
    { code: 'SBP2', row: 'Predictive Data', direction: 'benign', strength: 'Supporting', text: 'Silent mutation (no predicted impact on splicing)' },
    { code: 'OM2', row: 'Predictive Data', direction: 'oncogenic', strength: 'Moderate', text: 'Protein length change: in-frame deletion or insertion, or stop-loss in a tumor suppressor' },
    { code: 'OM4', row: 'Predictive Data', direction: 'oncogenic', strength: 'Moderate', text: 'Missense change at an amino acid residue where a different missense change determined to be oncogenic has been documented' },
    { code: 'OS1', row: 'Predictive Data', direction: 'oncogenic', strength: 'Strong', text: 'Same amino acid change as a previously established oncogenic mutation' },
    { code: 'OVS1', row: 'Predictive Data', direction: 'oncogenic', strength: 'Very Strong', text: 'Null variant in tumor suppressor' },
    { code: 'OP3', row: 'Cancer Hotspots', direction: 'oncogenic', strength: 'Supporting', text: 'Cancer hotspot with low frequency of recurrence' },
    { code: 'OM3', row: 'Cancer Hotspots', direction: 'oncogenic', strength: 'Moderate', text: 'Cancer hotspot with moderate frequency of recurrence' },
    { code: 'OS3', row: 'Cancer Hotspots', direction: 'oncogenic', strength: 'Strong', text: 'Cancer hotspot with high frequency of recurrence' },
    { code: 'SBP1', row: 'Computational Evidence', direction: 'benign', strength: 'Supporting', text: 'All utilized lines of computational evidence suggest no impact of a variant' },
    { code: 'OP1', row: 'Computational Evidence', direction: 'oncogenic', strength: 'Supporting', text: 'All utilized lines of computational evidence support oncogenicity' },
    { code: 'OP2', row: 'Tumor Type', direction: 'oncogenic', strength: 'Supporting', text: 'Malignancy with a single genetic etiology' }
];
// The scale is drawn in whole points, one slot each, from -12 to +14: wide
// enough for nearly every total, and a total beyond either end is pinned to
// that end with its real number on the label. `from`/`to` are the slots a band
// covers on the drawing; `range` is the SOP's range, whose outer ends are open.
const ONCOGENICITY_SCALE_BANDS = [
    { classification: 'Benign', key: 'benign', short: 'B', from: -12, to: -7, range: '≤ −7' },
    { classification: 'Likely benign', key: 'likely-benign', short: 'LB', from: -6, to: -1, range: '−6 to −1' },
    { classification: 'Uncertain significance', key: 'vus', short: 'VUS', from: 0, to: 5, range: '0 to 5' },
    { classification: 'Likely oncogenic', key: 'likely-oncogenic', short: 'LO', from: 6, to: 9, range: '6 to 9' },
    { classification: 'Oncogenic', key: 'oncogenic', short: 'O', from: 10, to: 14, range: '≥ 10' }
];
const ONCOGENICITY_SOP_URL = 'https://pubmed.ncbi.nlm.nih.gov/35101336/';

// "+4", "−4", "0": the sign is always written, so direction never rests on colour.
function oncogenicityPointsText(points) {
    const value = Number(points) || 0;
    return value > 0 ? `+${value}` : value < 0 ? `−${Math.abs(value)}` : '0';
}

function oncogenicityPointsLabel(points) {
    return `${oncogenicityPointsText(points)} ${Math.abs(Number(points) || 0) === 1 ? 'point' : 'points'}`;
}

// Where a total sits along the scale, as a percentage of its width (the middle
// of that point's slot), and whether it lies beyond the drawn range.
function oncogenicityScalePosition(total) {
    const first = ONCOGENICITY_SCALE_BANDS[0].from;
    const last = ONCOGENICITY_SCALE_BANDS.at(-1).to;
    const value = Number.isFinite(Number(total)) ? Math.round(Number(total)) : 0;
    const drawn = Math.min(last, Math.max(first, value));
    return { percent: ((drawn - first + 0.5) / (last - first + 1)) * 100, offScale: drawn !== value };
}

function oncogenicityBandFor(total) {
    const { from } = ONCOGENICITY_SCALE_BANDS[0];
    const { to } = ONCOGENICITY_SCALE_BANDS.at(-1);
    const drawn = Math.min(to, Math.max(from, Math.round(Number(total) || 0)));
    return ONCOGENICITY_SCALE_BANDS.find(band => drawn >= band.from && drawn <= band.to);
}

// What the page says when the review's own classification and the points it
// earned disagree. Empty when they agree.
function oncogenicityDisagreementText(stated, scoring) {
    if (!scoring || scoring.agrees_with_classification !== false) return '';
    const label = stated || 'Insufficient evidence';
    if (!scoring.criteria?.length && !scoring.not_counted?.length) {
        return `The review states ${label} but applied no ClinGen/CGC/VICC criteria, so the points do not support that classification.`;
    }
    return `The review states ${label}, but the criteria that count add up to ${oncogenicityPointsLabel(scoring.total_points)}, `
        + `which is ${scoring.classification} under the ClinGen/CGC/VICC point ranges.`;
}

function buildOncogenicityScale(scoring) {
    const columns = ONCOGENICITY_SCALE_BANDS.map(band => `minmax(0, ${band.to - band.from + 1}fr)`).join(' ');
    const active = oncogenicityBandFor(scoring.total_points);
    const { percent, offScale } = oncogenicityScalePosition(scoring.total_points);
    const summary = `${oncogenicityPointsLabel(scoring.total_points)}: ${scoring.classification}`;

    const scale = document.createElement('div');
    scale.className = 'onc-scale';
    scale.setAttribute('role', 'img');
    scale.setAttribute('aria-label', `ClinGen/CGC/VICC point scale. ${summary}.`);

    const plot = document.createElement('div');
    plot.className = 'onc-scale-plot';
    const left = `${percent.toFixed(3)}%`;
    const marker = document.createElement('div');
    marker.className = 'onc-scale-marker';
    marker.style.left = left;
    marker.title = offScale ? `${summary} (beyond the drawn range)` : summary;
    // The label sits over the marker, but is held inside the scale: at either
    // end it stops short of the edge instead of running off the card.
    const value = document.createElement('div');
    value.className = 'onc-scale-value';
    value.style.left = `clamp(var(--onc-label-half), ${left}, calc(100% - var(--onc-label-half)))`;
    value.textContent = oncogenicityPointsLabel(scoring.total_points);
    plot.append(value, marker);

    const bar = document.createElement('div');
    bar.className = 'onc-scale-bar';
    bar.style.gridTemplateColumns = columns;
    const labels = document.createElement('div');
    labels.className = 'onc-scale-labels';
    labels.style.gridTemplateColumns = columns;
    for (const band of ONCOGENICITY_SCALE_BANDS) {
        const segment = document.createElement('div');
        segment.className = `onc-band onc-band-${band.key}`;
        segment.style.setProperty('--onc-slots', String(band.to - band.from + 1));
        segment.title = `${band.classification}: ${band.range} points`;
        bar.appendChild(segment);

        const label = document.createElement('div');
        label.className = `onc-scale-label${band === active ? ' is-active' : ''}`;
        const full = document.createElement('div');
        full.className = 'onc-label-full';
        full.textContent = band.classification;
        const short = document.createElement('abbr');
        short.className = 'onc-label-short';
        short.title = band.classification;
        short.textContent = band.short;
        const range = document.createElement('div');
        range.className = 'onc-label-range';
        range.textContent = band.range;
        label.append(full, short, range);
        labels.appendChild(label);
    }
    plot.appendChild(bar);
    scale.append(plot, labels);
    return scale;
}

function buildOncogenicityTable(scoring) {
    const applied = new Map((scoring.criteria || []).map(item => [item.code, item]));
    const notCounted = new Set((scoring.not_counted || []).map(item => item.code));

    const table = document.createElement('table');
    table.className = 'onc-table';
    const caption = document.createElement('caption');
    caption.className = 'sr-only';
    caption.textContent = 'ClinGen/CGC/VICC oncogenicity evidence criteria by category and strength, with the criteria this review applied marked.';
    table.appendChild(caption);

    const headCell = (text, { scope = 'col', className = '', span = 0 } = {}) => {
        const cell = document.createElement('th');
        cell.setAttribute('scope', scope);
        if (className) cell.className = className;
        if (span) cell.setAttribute('colspan', String(span));
        cell.textContent = text;
        return cell;
    };
    const thead = document.createElement('thead');
    const directions = document.createElement('tr');
    const corner = document.createElement('td');
    corner.className = 'onc-corner';
    directions.appendChild(corner);
    for (const [direction, label] of [['benign', 'Benign'], ['oncogenic', 'Oncogenic']]) {
        directions.appendChild(headCell(label, {
            scope: 'colgroup', className: `onc-dir onc-dir-${direction}`,
            span: ONCOGENICITY_TABLE_COLUMNS.filter(column => column.direction === direction).length
        }));
    }
    const strengths = document.createElement('tr');
    strengths.appendChild(headCell('Evidence strength', { scope: 'row' }));
    const points = document.createElement('tr');
    points.appendChild(headCell('Points', { scope: 'row' }));
    for (const column of ONCOGENICITY_TABLE_COLUMNS) {
        strengths.appendChild(headCell(column.strength));
        const sign = column.direction === 'benign' ? -1 : 1;
        points.appendChild(headCell(oncogenicityPointsText(sign * ONCOGENICITY_STRENGTH_POINTS[column.strength]), { className: 'onc-points' }));
    }
    thead.append(directions, strengths, points);
    table.appendChild(thead);

    const tbody = document.createElement('tbody');
    for (const row of ONCOGENICITY_TABLE_ROWS) {
        const tr = document.createElement('tr');
        tr.appendChild(headCell(row, { scope: 'row' }));
        for (const column of ONCOGENICITY_TABLE_COLUMNS) {
            const td = document.createElement('td');
            const criteria = ONCOGENICITY_TABLE_CRITERIA.filter(criterion => criterion.row === row
                && criterion.direction === column.direction && criterion.strength === column.strength);
            for (const criterion of criteria) {
                const item = applied.get(criterion.code);
                const box = document.createElement('div');
                box.className = `onc-crit onc-${criterion.direction}`;
                box.dataset.code = criterion.code;
                const head = document.createElement('div');
                head.className = 'onc-crit-head';
                const code = document.createElement('div');
                code.className = 'onc-code';
                code.textContent = criterion.code;
                head.appendChild(code);
                if (item || notCounted.has(criterion.code)) {
                    const state = document.createElement('div');
                    state.className = 'onc-crit-state';
                    if (item) {
                        box.classList.add('is-met');
                        // The stylesheet draws the tick; these words are its spoken form.
                        const spoken = document.createElement('div');
                        spoken.className = 'sr-only';
                        spoken.textContent = 'Applied: ';
                        state.append(spoken, document.createTextNode(
                            item.downgraded_from ? `${oncogenicityPointsText(item.points)} as ${item.strength}` : oncogenicityPointsText(item.points)));
                    } else {
                        box.classList.add('is-not-counted');
                        state.textContent = 'not counted';
                    }
                    head.appendChild(state);
                }
                const text = document.createElement('div');
                text.className = 'onc-crit-text';
                text.textContent = criterion.text;
                box.append(head, text);
                td.appendChild(box);
            }
            tr.appendChild(td);
        }
        tbody.appendChild(tr);
    }
    table.appendChild(tbody);
    return table;
}

// One line per criterion the review listed: what it counted for, and the finding
// the review gave for it. This is the table and the scale again, in words.
// `withoutEvidence` is what to say where the review named a criterion and gave
// no finding for it; left empty, such an entry shows no second line.
function buildOncogenicityCriteriaList(items, className, describe, withoutEvidence = '') {
    const list = document.createElement('ul');
    list.className = `onc-criteria-list ${className}`;
    for (const item of items) {
        const li = document.createElement('li');
        const code = document.createElement('div');
        code.className = 'onc-code';
        code.textContent = item.code;
        const detail = document.createElement('div');
        detail.className = 'onc-criteria-detail';
        detail.textContent = describe(item);
        li.append(code, detail);
        if (item.evidence || withoutEvidence) {
            const evidence = document.createElement('div');
            evidence.className = `onc-criteria-evidence${item.evidence ? '' : ' is-missing'}`;
            evidence.textContent = item.evidence || withoutEvidence;
            li.appendChild(evidence);
        }
        list.appendChild(li);
    }
    return list;
}

// On a narrow screen the table scrolls sideways inside its own box, and for an
// oncogenic variant the columns it opens on are the empty benign ones. Scroll
// that box (never the page) so the leftmost applied criterion sits just past
// the row labels, which stay in place.
function revealAppliedOncogenicityCriteria(section) {
    const wrap = section?.querySelector('.onc-table-wrap');
    if (!wrap || typeof wrap.getBoundingClientRect !== 'function' || !(wrap.scrollWidth > wrap.clientWidth)) return;
    const applied = [...wrap.querySelectorAll('.onc-crit.is-met')];
    const rowLabel = wrap.querySelector('tbody th');
    if (!applied.length || !rowLabel) return;
    const leftmost = Math.min(...applied.map(box => box.getBoundingClientRect().left));
    wrap.scrollLeft += leftmost - rowLabel.getBoundingClientRect().right - 8;
}

// The whole section, or null when the review carries no scoring to draw (an
// older backend, or a review that scored nothing).
function buildOncogenicityEvidence(somatic) {
    const scoring = somatic?.scoring;
    if (!scoring || !Array.isArray(scoring.criteria) || !Number.isFinite(Number(scoring.total_points))) return null;
    const section = document.createElement('section');
    section.className = 'onc-evidence';

    const title = document.createElement('h4');
    title.textContent = 'ClinGen/CGC/VICC oncogenicity evidence';
    section.appendChild(title);

    const count = scoring.criteria.length;
    const total = document.createElement('p');
    total.className = 'onc-total';
    const figure = document.createElement('strong');
    figure.textContent = oncogenicityPointsLabel(scoring.total_points);
    total.append(figure, document.createTextNode(
        ` · ${scoring.classification} · ${count === 0 ? 'no criteria applied' : count === 1 ? '1 criterion applied' : `${count} criteria applied`}`));
    section.appendChild(total);

    const disagreement = oncogenicityDisagreementText(somatic.classification, scoring);
    if (disagreement) {
        const note = document.createElement('p');
        note.className = 'onc-disagreement';
        note.textContent = disagreement;
        section.appendChild(note);
    }

    section.appendChild(buildOncogenicityScale(scoring));

    // The table and, above it, a line the stylesheet shows only where the table
    // is wider than the card and so scrolls sideways.
    const block = document.createElement('div');
    block.className = 'onc-table-block';
    const hint = document.createElement('p');
    hint.className = 'onc-table-hint';
    hint.textContent = 'Scroll the table sideways to see every column.';
    const wrap = document.createElement('div');
    wrap.className = 'onc-table-wrap';
    wrap.tabIndex = 0;
    wrap.setAttribute('role', 'region');
    wrap.setAttribute('aria-label', 'Oncogenicity evidence criteria table');
    wrap.appendChild(buildOncogenicityTable(scoring));
    block.append(hint, wrap);
    section.appendChild(block);

    if (count) {
        // A criterion counts whether or not the review said what meets it, so a
        // missing finding is stated: the reader should know the points are unexplained.
        section.appendChild(buildOncogenicityCriteriaList(scoring.criteria, 'onc-applied', item =>
            `${item.strength}${item.downgraded_from ? ` (lowered from ${item.downgraded_from})` : ''} · ${oncogenicityPointsLabel(item.points)}`,
        'The review gave no finding for this criterion.'));
    }
    if (Array.isArray(scoring.not_counted) && scoring.not_counted.length) {
        const heading = document.createElement('p');
        heading.className = 'onc-not-counted-title';
        heading.textContent = 'Listed by the review but not counted';
        section.append(heading, buildOncogenicityCriteriaList(scoring.not_counted, 'onc-not-counted', item => item.reason || 'Not counted.'));
    }

    const source = document.createElement('p');
    source.className = 'onc-source';
    source.append(document.createTextNode('The AI review names the criteria; the points and their total are computed from the '));
    appendEvidenceLink(source, 'ClinGen/CGC/VICC oncogenicity SOP', ONCOGENICITY_SOP_URL);
    source.append(document.createTextNode(' (Horak et al., 2022).'));
    section.appendChild(source);
    return section;
}

function renderAiReview(review, targetEl) {
    targetEl.innerHTML = '';
    const disclaimer = document.createElement('div');
    disclaimer.className = 'ai-review-disclaimer';
    disclaimer.textContent = 'AI-generated research summary only. Verify with current FDA labeling, guidelines, curated databases, and trial eligibility criteria before any clinical use.';
    targetEl.appendChild(disclaimer);

    appendAiReviewAssessments(targetEl, review);

    const summary = document.createElement('p');
    summary.className = 'ai-review-summary';
    summary.textContent = review?.summary || 'No AI summary returned.';
    targetEl.appendChild(summary);

    const oncogenicityEvidence = buildOncogenicityEvidence(review?.somatic_oncogenicity);
    if (oncogenicityEvidence) {
        targetEl.appendChild(oncogenicityEvidence);
        revealAppliedOncogenicityCriteria(oncogenicityEvidence);
    }

    const therapiesTitle = document.createElement('h4');
    therapiesTitle.textContent = 'FDA-approved therapies';
    targetEl.appendChild(therapiesTitle);
    appendListOrEmpty(targetEl, review?.fda_approved_therapies, 'No FDA-approved therapies were returned by the AI review for this context.');

    const resistanceTitle = document.createElement('h4');
    resistanceTitle.textContent = 'Resistance or lack of benefit';
    targetEl.appendChild(resistanceTitle);
    appendListOrEmpty(targetEl, review?.resistance_or_lack_of_benefit, 'No supported resistance findings in this review.');

    const trialsTitle = document.createElement('h4');
    trialsTitle.textContent = 'Clinical trials';
    targetEl.appendChild(trialsTitle);
    appendListOrEmpty(targetEl, review?.clinical_trials, 'No clinical trials were returned by the AI review for this context.');

    if (Array.isArray(review?.limitations) && review.limitations.length > 0) {
        const limitationsTitle = document.createElement('h4');
        limitationsTitle.textContent = 'Limitations';
        targetEl.appendChild(limitationsTitle);
        appendListOrEmpty(targetEl, review.limitations, '');
    }
}


// resolvedAlleles: optional { chrom, pos, ref, alt } from resolveVcfAlleles().
function buildSpliceAiApiVariant(rawInput, gVariant, annotation, resolvedAlleles) {
    if (resolvedAlleles && resolvedAlleles.chrom && resolvedAlleles.pos && resolvedAlleles.ref && resolvedAlleles.alt) {
        return `chr${String(resolvedAlleles.chrom).replace(/^chr/i, '')}-${resolvedAlleles.pos}-${resolvedAlleles.ref}-${resolvedAlleles.alt}`;
    }
    const tuple = buildVariantCoordinateTuple(rawInput, gVariant);
    const vcfData = annotation && annotation.vcf;
    if (!tuple) return '';
    const chrom = tuple.chrom.replace(/^chr/i, 'chr');
    const alleles = tupleVcfAlleles(tuple, vcfData);
    if (!chrom || !alleles) return '';
    return `${chrom}-${alleles.pos}-${alleles.ref}-${alleles.alt}`;
}

async function fetchSpliceAiPrediction(variant, options = {}) {
    if (!variant) return null;
    const params = new URLSearchParams({
        variant,
        hg: String(options.hg || '37'),
        distance: String(options.distance || 500),
        mask: String(options.mask ?? 0),
        bc: String(options.bc || 'basic')
    });
    const endpoint = getConfiguredApiEndpoint('SPLICEAI_API_ENDPOINT', '/api/spliceai');
    const res = await fetchWithTimeout(appendQueryParams(endpoint, params), {}, API_TIMEOUT_MS.spliceai);
    if (!res.ok) throw new Error(`SpliceAI proxy error: ${res.status}`);
    const payload = await res.json();
    if (payload?.error) throw new Error(payload.error);
    return payload;
}

function getSpliceAiScoreSummary(payload) {
    const scores = Array.isArray(payload?.data?.scores) ? payload.data.scores : [];
    const deltaKeys = ['DS_AG', 'DS_AL', 'DS_DG', 'DS_DL'];
    const positionKeys = { DS_AG: 'DP_AG', DS_AL: 'DP_AL', DS_DG: 'DP_DG', DS_DL: 'DP_DL' };
    let best = null;
    const transcripts = scores.map((score) => {
        const deltas = deltaKeys.map((key) => {
            const value = Number(score[key]);
            return {
                key,
                label: key.replace('DS_', ''),
                value: Number.isFinite(value) ? value : null,
                position: score[positionKeys[key]] ?? null
            };
        });
        const transcriptBest = deltas.reduce((acc, item) => {
            if (item.value === null) return acc;
            if (!acc || item.value > acc.value) return item;
            return acc;
        }, null);
        const row = {
            transcript: score.t_id || score.NAME || '',
            gene: score.gene_name || score.g_name || score.SYMBOL || '',
            strand: score.t_strand || score.STRAND || '',
            priority: score.t_priority || '',
            best: transcriptBest,
            deltas
        };
        if (transcriptBest && (!best || transcriptBest.value > best.value)) {
            best = { ...transcriptBest, transcript: row.transcript, gene: row.gene, priority: row.priority };
        }
        return row;
    });
    return { best, transcripts };
}

async function fetchMyVariant(variant) {
    const encoded = encodeURIComponent(variant);
    const url = `https://myvariant.info/v1/variant/${encoded}`;
    const response = await fetchWithRetry(url, {}, API_TIMEOUT_MS.myvariant, {
        attempts: 2,
        onAttempt: ({ attempt, attempts }) => LookupProgress.attempt('myvariant', attempt, attempts)
    });
    if (!response.ok) {
        const text = await response.text();
        const err = new Error(`MyVariant.info request failed (${response.status}): ${text}`);
        err.status = response.status;
        // 404 is the normal answer for an indel MyVariant does not index — it is
        // "no record here", not a failure, and must not be reported as an outage.
        err.notFound = response.status === 404;
        err.retryable = RETRYABLE_HTTP_STATUS.has(response.status);
        throw err;
    }
    const annotation = await response.json();
    if (normalizedGenomicId(variant) && normalizedGenomicId(annotation?._id) !== normalizedGenomicId(variant)) {
        throw new Error('MyVariant returned an annotation for a different genomic allele.');
    }
    return withoutUnusableBlocks(annotation);
}

/*
 * A MyVariant record minus the blocks that cannot be used for the variant it
 * is filed under.
 *
 * snpEff's hg19 database has no mitochondrial gene models beyond the two rRNA
 * genes. Everything else in the mitochondrial genome is reported as
 * "intergenic_region" against a made-up feature, "RNR2-END" — m.8993T>G
 * (MT-ATP6 p.Leu156Arg, NARP), m.11778G>A (MT-ND4, LHON), m.3243A>G (MT-TL1,
 * MELAS): nine of nine well-known variants checked. That block named the
 * gene, the transcript, the coding change and the effect on the page, and
 * went to the AI review as the variant's consequence. It is set aside, with
 * the reason left in the raw JSON; VEP and CADD describe these variants.
 */
function withoutUnusableBlocks(record) {
    if (!record || typeof record !== 'object' || !record.snpeff) return record;
    if (!normalizedGenomicId(record._id).startsWith('chrmt:')) return record;
    const { snpeff, ...rest } = record;
    return { ...rest, _not_used: { snpeff: 'snpEff (hg19) has no mitochondrial gene models: it reports these variants as intergenic' } };
}

// Fetch variant consequence information from the Ensembl VEP HGVS endpoint on the GRCh37 server.
// Given a genomic HGVS string (e.g. "chr14:g.95583003del"), this helper removes the
// leading "chr" and calls the GRCh37 VEP HGVS endpoint. It returns an array of
// transcript consequences (if any) from the response. If the request fails or no
// consequences are found, it throws an error. We use GRCh37 here because many
// clinical variant coordinates (e.g. hg19) are based on this assembly.


// Resolve a reliable gene symbol from VEP consequences. Prefer explicit non-chromosome
// symbols from VEP, then resolve Ensembl gene IDs (ENSG...) via lookup, and finally
// fall back to transcript-gene mapping from the variant_recoder payload.
async function resolveGeneSymbolFromVep(consequences, recoderData, mostSevere = '') {
    if (!Array.isArray(consequences) || consequences.length === 0) return '';

    // Rank consequences so that a gene actually altered by the variant is preferred over a
    // neighbouring gene that VEP only reports as an upstream/downstream/intergenic variant.
    // Without this, a nearby gene (e.g. RRP9 listed as an upstream_gene_variant) can mask the
    // gene that truly carries the change (e.g. PARP3 with an inframe deletion).
    const isNeighbourOnly = (c) => {
        const terms = Array.isArray(c?.consequence_terms) ? c.consequence_terms : [];
        if (terms.length === 0) return false;
        return terms.every(t => /^(upstream_gene_variant|downstream_gene_variant|intergenic_variant)$/i.test(String(t)));
    };
    const hasCodingEffect = (c) => Boolean(c?.hgvsp || c?.amino_acids || c?.protein_start != null || c?.hgvsc);
    const scoreConsequence = (c) => (hasCodingEffect(c) ? 2 : 0) + (isNeighbourOnly(c) ? 0 : 1);
    // Rows of equal standing — for a variant between genes, all of them — used to
    // be taken in the order VEP lists them, which is transcript order. So
    // m.16300A>C, 277 bp upstream of MT-TP, was labelled MT-ND4: a gene 4 kb away
    // that it lies *downstream* of, beside the effect "upstream_gene_variant".
    // The gene named is the one the reported effect is about, and of several
    // such, the nearest (a row for a gene the variant lies in has no distance).
    const carriesReportedEffect = (c) => (mostSevere && Array.isArray(c?.consequence_terms)
        && c.consequence_terms.some(t => String(t) === mostSevere) ? 1 : 0);
    const distanceOf = (c) => (Number.isFinite(Number(c?.distance)) ? Number(c.distance) : 0);
    const rankedConsequences = [...consequences].sort((a, b) => scoreConsequence(b) - scoreConsequence(a)
        || carriesReportedEffect(b) - carriesReportedEffect(a)
        || distanceOf(a) - distanceOf(b));

    // 1) Prefer any direct gene_symbol that is not chromosome-like, from the highest-ranked
    // (variant-overlapping) consequences first.
    for (const c of rankedConsequences) {
        const sym = c?.gene_symbol ? String(c.gene_symbol).trim() : '';
        if (sym && !isChromosomeLikeGeneSymbol(sym)) return sym;
    }

    // 2) Resolve via Ensembl gene IDs when available.
    const geneIds = Array.from(new Set(
        consequences
            .map(c => (c?.gene_id ? String(c.gene_id).trim() : ''))
            .filter(id => /^ENSG\d+/i.test(id))
    ));
    for (const geneId of geneIds) {
        try {
            const url = `https://grch37.rest.ensembl.org/lookup/id/${encodeURIComponent(geneId)}?content-type=application/json`;
            const resp = await fetchWithTimeout(url, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.lookup);
            if (!resp.ok) continue;
            const data = await resp.json();
            const sym = data?.display_name ? String(data.display_name).trim() : '';
            if (sym && !isChromosomeLikeGeneSymbol(sym)) return sym;
        } catch {
            // ignore and continue other IDs
        }
    }

    // 3) Derive gene from transcript IDs via variant_recoder, then resolve gene symbol.
    const txIds = Array.from(new Set(
        consequences
            .map(c => (c?.transcript_id ? String(c.transcript_id).trim() : ''))
            .filter(Boolean)
    ));
    if (Array.isArray(recoderData) && recoderData.length > 0 && txIds.length > 0) {
        const recEntry = recoderData[0];
        for (const subVal of Object.values(recEntry || {})) {
            if (!subVal || typeof subVal !== 'object') continue;
            const hgvscList = Array.isArray(subVal.hgvsc) ? subVal.hgvsc : (subVal.hgvsc ? [subVal.hgvsc] : []);
            for (const sc of hgvscList) {
                const tx = String(sc).split(':')[0].trim();
                if (!txIds.includes(tx)) continue;
                if (/^ENST\d+/i.test(tx)) {
                    try {
                        const txUrl = `https://grch37.rest.ensembl.org/lookup/id/${encodeURIComponent(tx)}?content-type=application/json`;
                        const txResp = await fetchWithTimeout(txUrl, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.lookup);
                        if (!txResp.ok) continue;
                        const txData = await txResp.json();
                        const parentGeneId = txData?.Parent ? String(txData.Parent).trim() : '';
                        if (!/^ENSG\d+/i.test(parentGeneId)) continue;
                        const gUrl = `https://grch37.rest.ensembl.org/lookup/id/${encodeURIComponent(parentGeneId)}?content-type=application/json`;
                        const gResp = await fetchWithTimeout(gUrl, { headers: { 'Accept': 'application/json' } }, API_TIMEOUT_MS.lookup);
                        if (!gResp.ok) continue;
                        const gData = await gResp.json();
                        const sym = gData?.display_name ? String(gData.display_name).trim() : '';
                        if (sym && !isChromosomeLikeGeneSymbol(sym)) return sym;
                    } catch {
                        // keep trying
                    }
                }
            }
        }
    }

    // 4) Last resort: keep first available non-empty symbol, even if chromosome-like.
    for (const c of consequences) {
        const sym = c?.gene_symbol ? String(c.gene_symbol).trim() : '';
        if (sym) return sym;
    }
    return '';
}

// Ensembl's GRCh37 services — and the archive of them (release 99, of 2020),
// which is kept on other machines and goes on answering when they do not.
const ENSEMBL_GRCH37 = 'https://grch37.rest.ensembl.org';

/*
 * VEP's answer for one variant from one Ensembl host: { data, refseqFailed }.
 *
 * HGVS notations are requested (hgvs=1) so hgvsc/hgvsp strings come back per
 * transcript, on the RefSeq transcript set (refseq=1): the rest of the app
 * selects and displays the canonical isoform by RefSeq NM_ accession, so RefSeq
 * notations (NM_005485.6:c.52_54del, NP_005476.4:p.Lys18del) match the
 * nomenclature users expect. Ensembl's own set is the fallback where RefSeq
 * gives no transcript consequences, or its request fails.
 *
 * `reliable`, where given, says which of the RefSeq set's rows may be used
 * (see archiveRowReliable); if none that names a coding change is left,
 * Ensembl's own set is asked, as where RefSeq has no transcript at all.
 */
async function fetchVepFrom(host, hgvs, { onAttempt = null, reliable = null } = {}) {
    const requestVep = async (useRefseq) => {
        const params = useRefseq ? 'hgvs=1&refseq=1&mane=1&canonical=1' : 'hgvs=1&mane=1&canonical=1';
        const url = `${host}/vep/human/hgvs/${encodeURIComponent(hgvs)}?content-type=application/json&${params}`;
        const response = await fetchWithRetry(url, {
            headers: {
                'Accept': 'application/json'
            }
        }, API_TIMEOUT_MS.vep, {
            attempts: 2,
            onAttempt
        });
        if (!response.ok) {
            const text = await response.text();
            const err = new Error(`VEP HGVS request failed (${response.status}): ${text}`);
            err.status = response.status;
            err.retryable = RETRYABLE_HTTP_STATUS.has(response.status);
            throw err;
        }
        const data = await response.json();
        if (!Array.isArray(data) || data.length === 0) {
            throw new Error('No VEP HGVS data found');
        }
        return data;
    };
    let data;
    // RefSeq has no transcript accessions for the 37 mitochondrial genes, and
    // VEP's RefSeq set fills the gap with names of its own: m.8993T>G comes back
    // as gene "ATP6", transcript "ATP6.1". Ensembl's set gives the HGNC symbol
    // and a real transcript (MT-ATP6, ENST00000361899), so use that one there.
    const mitochondrial = /^MT?:/i.test(hgvs);
    // True when the rows returned are Ensembl's only because the RefSeq request
    // failed — as opposed to RefSeq having no transcript at this position.
    let refseqFailed = false;
    try {
        data = await requestVep(!mitochondrial);
        let cons = (data[0] && data[0].transcript_consequences) || [];
        let dropped = false;
        if (reliable && !mitochondrial) {
            const kept = cons.filter(reliable);
            dropped = kept.length < cons.length;
            if (dropped) data = [{ ...data[0], transcript_consequences: kept }, ...data.slice(1)];
            cons = kept;
        }
        if ((cons.length === 0 || (dropped && !cons.some(row => row && row.hgvsc))) && !mitochondrial) {
            data = await requestVep(false);
        }
    } catch (refseqErr) {
        // If the RefSeq request failed outright, fall back to the default Ensembl transcript set.
        if (mitochondrial) throw refseqErr;
        refseqFailed = true;
        data = await requestVep(false);
    }
    return { data, refseqFailed };
}

/*
 * May a row of the ARCHIVE's VEP answer be used? Not one on a RefSeq transcript
 * that VEP itself flags as not matching the genome before or within its coding
 * sequence (`refseq_match`: rseq_5p_mismatch, rseq_cds_mismatch). The VEP of
 * that release can count such a transcript's coding positions a base off:
 * PTEN's NM_000314.6, whose 5' UTR differs from GRCh37 by one base, comes back
 * "c.1101del" for the allele that is c.1100del on every other PTEN transcript
 * it has, on Ensembl's own, and on NM_000314.8 as NCBI and the current service
 * place it. (Of 145 archived rows compared with the current service's, the one
 * wrong coding position was on a row so flagged.) A mismatch after the coding
 * sequence — most are the poly-A tail — moves no coding position.
 */
function archiveRowReliable(row) {
    return ![].concat((row && row.refseq_match) || []).some(flag => /^rseq_(?:5p|cds)_mismatch$/.test(String(flag)));
}

/*
 * VEP's consequences for a variant on GRCh37.
 *
 * They came from one place, Ensembl's GRCh37 service, and when that is down —
 * HTTP 500 from every endpoint, its "ping" included, which a browser reports
 * as a network error because the error page carries no CORS header — a
 * variant nobody else has a record of could not be looked up at all:
 * "17 7576910 TP53 G GGT" ended in "Lookup could not complete: … did not
 * respond".
 *
 * Ensembl keeps an archive of the same services for the same assembly, which
 * went on answering through that. So where the current service fails, or has
 * not answered after a head start, the archive is asked as well and the first
 * of the two to answer is taken — `archive` is then true, and the result says
 * so wherever it is shown: the archive's transcripts are those of 2020, in the
 * versions of that day, and none of them is flagged MANE Select. Rows it
 * cannot be relied on for are left out (archiveRowReliable).
 *
 * That is for an ALLELE: a chromosomal position means the same in both. A NAME
 * (NM_000546.6:c.…) is read on the transcripts a service has, and the archive,
 * which has none of the newer RefSeq versions, would refuse names the current
 * service reads; it is not asked about those. A name on one of Ensembl's own
 * transcripts is the exception: GRCh37's are the same in both, version for
 * version, so the archive reads "ENST00000288602.6:c.1799T>A" as the current
 * service does (and the main, GRCh38, host does not: see recoderHostsFor).
 *
 * Nor is a refusal of the archive's taken for an answer: only the current
 * service's is (a wrong reference base, say).
 */
async function fetchVepHgvsHg19(variant) {
    if (!variant) throw new Error('No variant provided');
    // Normalize: strip leading "chr" prefix (case-insensitive) before the colon
    let hgvs = variant;
    const m = variant.match(/^chr([\w]+):g\.(.+)$/i);
    if (m) {
        hgvs = `${m[1]}:g.${m[2]}`;
    }
    const current = fetchVepFrom(ENSEMBL_GRCH37, hgvs,
        { onAttempt: ({ attempt, attempts }) => LookupProgress.attempt('vep', attempt, attempts) });
    let answer;
    let archive = false;
    if (!/^(?:[1-9]|1\d|2[0-2]|X|Y|MT?):g\./i.test(hgvs) && !namesEnsemblTranscript(hgvs)) {
        answer = await current;
    } else {
        // A service that is down has no answer; one that refuses the allele has given its answer.
        let currentErr = null;
        const either = await answerFromEither(
            current.catch((err) => {
                if (!err || !err.retryable) throw err;
                currentErr = err;
                return null;
            }),
            () => fetchVepFrom(ENSEMBL_GRCH37_ARCHIVE, hgvs, { reliable: archiveRowReliable }).catch((err) => {
                console.warn('Ensembl\'s GRCh37 archive gave no VEP answer:', err);
                return null;
            }),
            API_TIMEOUT_MS.vepArchiveHeadStart);
        if (!either.answer) throw currentErr || new Error('VEP HGVS request failed');
        answer = either.answer;
        archive = either.second;
    }
    // Extract transcript consequences list from the first result
    const first = answer.data[0];
    const consequences = first.transcript_consequences || [];
    return {
        vepData: answer.data,
        consequences,
        mostSevere: first.most_severe_consequence || '',
        gVariant: buildGenomicHgvsFromVep(first),
        refseqFailed: answer.refseqFailed,
        archive
    };
}

function parseProteinTargetFromQueryVariant(variantPart) {
    if (!variantPart) return null;
    const aaMap = {
        ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G',
        HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S',
        THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V'
    };
    const cleaned = String(variantPart).replace(/^p\./i, '').replace(/[^A-Za-z0-9]/g, '');
    const mTriple = cleaned.match(/^([A-Za-z]{3})(\d+)([A-Za-z]{3})$/);
    if (mTriple) {
        const triple = `${mTriple[1]}${mTriple[2]}${mTriple[3]}`.toUpperCase();
        const refSingle = aaMap[mTriple[1].toUpperCase()];
        const altSingle = aaMap[mTriple[3].toUpperCase()];
        const single = (refSingle && altSingle) ? `${refSingle}${mTriple[2]}${altSingle}` : '';
        return { triple, single };
    }
    const mSingle = cleaned.match(/^([A-Za-z])(\d+)([A-Za-z])$/);
    if (mSingle) {
        return { triple: '', single: `${mSingle[1].toUpperCase()}${mSingle[2]}${mSingle[3].toUpperCase()}` };
    }
    return null;
}

function parseMyVariantQueryIntent(identifier) {
    const out = { gene: '', proteinTarget: null, cdnaTarget: '' };
    if (!identifier) return out;
    const s = String(identifier).trim();
    const m = s.match(/^([A-Za-z0-9_.-]+)\s*[:\s]\s*(.+)$/);
    if (!m) return out;
    const variantPart = m[2].trim();
    // What precedes "g." is a sequence name — a chromosome or an accession —
    // never a gene. Reporting "CHR16" (or "7") as the gene made the transcript
    // pairing filter on it and discard every transcript.
    if (/^g\./i.test(variantPart)) return out;
    out.gene = m[1].toUpperCase();
    if (/^p\./i.test(variantPart)) {
        out.proteinTarget = parseProteinTargetFromQueryVariant(variantPart);
    } else if (/^c\./i.test(variantPart)) {
        out.cdnaTarget = variantPart.toLowerCase();
    }
    return out;
}

function getHitGenesUpper(hit) {
    const genes = new Set();
    const addGene = (g) => {
        if (!g) return;
        for (const value of [].concat(g)) genes.add(String(value).trim().toUpperCase());
    };
    for (const cadd of [].concat(hit?.cadd?.gene || [])) addGene(cadd?.genename || cadd?.symbol);
    addGene(hit?.dbnsfp?.genename);
    for (const gene of [].concat(hit?.dbsnp?.gene || [])) addGene(gene?.symbol);
    for (const clinvar of [].concat(hit?.clinvar || [])) {
        addGene(clinvarPreferredGene(clinvar));
        addGene(clinvar?.gene?.symbol);
    }
    if (hit?.snpeff?.ann) {
        const annList = Array.isArray(hit.snpeff.ann) ? hit.snpeff.ann : [hit.snpeff.ann];
        for (const ann of annList) {
            addGene(ann?.genename || ann?.gene_name);
        }
    }
    return genes;
}

function extractProteinNotationsFromHit(hit) {
    const vals = [];
    const pushVal = (v) => {
        if (!v) return;
        vals.push(String(v).trim());
    };
    if (hit?.dbnsfp?.hgvsp) {
        const list = Array.isArray(hit.dbnsfp.hgvsp) ? hit.dbnsfp.hgvsp : [hit.dbnsfp.hgvsp];
        for (const v of list) pushVal(v);
    }
    if (hit?.hgvsp) {
        const list = Array.isArray(hit.hgvsp) ? hit.hgvsp : [hit.hgvsp];
        for (const v of list) pushVal(v);
    }
    if (hit?.snpeff?.ann) {
        const annList = Array.isArray(hit.snpeff.ann) ? hit.snpeff.ann : [hit.snpeff.ann];
        for (const ann of annList) pushVal(ann?.hgvs_p);
    }
    return vals;
}

function extractCdnaNotationsFromHit(hit) {
    const vals = [];
    const pushVal = (v) => {
        if (!v) return;
        vals.push(String(v).trim().toLowerCase());
    };
    if (hit?.dbnsfp?.hgvsc) {
        const list = Array.isArray(hit.dbnsfp.hgvsc) ? hit.dbnsfp.hgvsc : [hit.dbnsfp.hgvsc];
        for (const v of list) pushVal(v);
    }
    if (hit?.hgvsc) {
        const list = Array.isArray(hit.hgvsc) ? hit.hgvsc : [hit.hgvsc];
        for (const v of list) pushVal(v);
    }
    if (hit?.snpeff?.ann) {
        const annList = Array.isArray(hit.snpeff.ann) ? hit.snpeff.ann : [hit.snpeff.ann];
        for (const ann of annList) pushVal(ann?.hgvs_c);
    }
    return vals;
}

function selectRecoderAlleles(data, query) {
    const intent = parseMyVariantQueryIntent(query);
    const accession = /^(?:NM_|NR_|ENST|LRG_)/i.test(intent.gene) ? intent.gene : '';
    const alleles = (data || []).flatMap(entry => Object.values(entry || {}))
        .filter(v => v && typeof v === 'object' && !Array.isArray(v) && (v.hgvsg || v.spdi || v.myvariant));
    if (data?.__vsFallback) return alleles; // exact NCBI HGVS contextual mapping
    if (data?.__fromRecords) return alleles; // MyVariant's own list for the protein change
    if (isGenomicVariant(query)) {
        // The recoder echoes its input, which for the mitochondrial chromosome is
        // spelled for Ensembl ("MT:g.…"), not as the query is ("chrMT:g.…").
        const spelling = value => normalizedGenomicId(value) || String(value || '').toLowerCase();
        return alleles.filter(v => spelling(v.input) === spelling(query));
    }
    const named = alleles.filter(v => {
        if (intent.cdnaTarget) return [].concat(v.hgvsc || []).some(value => {
            const h = splitTranscriptHgvs(value);
            return (!accession || sameTranscript(accession, h.transcript))
                && normalizeCdnaForMatch(h.change) === normalizeCdnaForMatch(intent.cdnaTarget);
        });
        if (intent.proteinTarget) return [].concat(v.hgvsp || []).some(value => sameProteinChange(
            parseProteinChange(splitTranscriptHgvs(value).change),
            parseProteinChange(intent.proteinTarget.triple || intent.proteinTarget.single)));
        return String(v.input || '').toLowerCase() === query.toLowerCase();
    });
    if (named.length) return named;
    return alleles.filter(v => recoderRespelling(v, query));
}

/*
 * Ensembl's own spelling of the name it was asked, where that differs: the
 * "NM_…:c.…" of this transcript in the answer, or ''.
 *
 * HGVS places an indel in a repeat at its 3'-most position, and Ensembl
 * answers in that form: asked for "NM_004985.5:c.34_36dup" it gives
 * c.36_38dup — the same duplication, written two bases along. The answer was
 * then discarded for not carrying the name as typed ("no transcript match")
 * and the name went to VEP as a last resort (see buildGenomicHgvsFromVep for
 * what became of it there).
 *
 * Accepted only where nothing is left to chance: the answer is to this very
 * query, the name is on an accession (a gene symbol leaves Ensembl to pick the
 * transcript), the answer carries a name on that same transcript, and both are
 * indels of the same size where the size can be read off them. A substitution
 * is never re-spelled.
 */
function recoderRespelling(allele, query) {
    const intent = parseMyVariantQueryIntent(query);
    if (!intent.cdnaTarget) return '';
    if (String(allele?.input || '').toLowerCase() !== String(query || '').toLowerCase()) return '';
    const asked = codingIndelSize(intent.cdnaTarget);
    if (asked === null) return '';
    for (const value of [].concat(allele.hgvsc || [])) {
        const h = splitTranscriptHgvs(value);
        // (The transcript asked for: a gene symbol is none, and matches no row.)
        if (!sameTranscript(intent.gene, h.transcript)) continue;
        if (normalizeCdnaForMatch(h.change) === normalizeCdnaForMatch(intent.cdnaTarget)) return '';
        const given = codingIndelSize(h.change);
        if (given !== null && (Number.isNaN(asked) || Number.isNaN(given) || asked === given)) return value;
    }
    return '';
}

// By how many bases a coding indel changes the length ("c.34_36dup" +3,
// "c.1521_1523del" -3, "c.35_36insAAA" +3, "c.34_35delinsTT" 0). NaN for an
// indel whose size its name does not show (a span across an exon boundary or
// the start codon); null when the name is not an indel at all.
function codingIndelSize(change) {
    const m = String(change || '').trim().match(/^[cn]\.([-*]?\d+(?:[+-]\d+)?)(?:_([-*]?\d+(?:[+-]\d+)?))?(delins|del|dup|ins)([A-Za-z]*)$/i);
    if (!m) return null;
    const [, from, to, kind, bases] = m;
    const type = kind.toLowerCase();
    const span = () => {
        if (!to) return 1;
        const a = from.match(/^([-*]?)(\d+)(?:([+-])(\d+))?$/);
        const b = to.match(/^([-*]?)(\d+)(?:([+-])(\d+))?$/);
        // Plain positions on one side of the start codon and of the stop.
        if (!a[3] && !b[3] && a[1] === b[1]) return Math.abs(Number(b[2]) - Number(a[2])) + 1;
        // Two offsets from the same exon boundary, the same way.
        if (a[3] && b[3] && a[1] === b[1] && a[2] === b[2] && a[3] === b[3]) return Math.abs(Number(b[4]) - Number(a[4])) + 1;
        return NaN;
    };
    if (type === 'ins') return bases ? bases.length : NaN;
    if (type === 'dup') return span();
    if (type === 'del') return -span();
    return bases ? bases.length - span() : NaN;
}

// The recoder's transcript rows for the allele `genomic`. `query` is what the
// recoder was asked.
function recoderTranscriptsForGenomic(data, genomic, query = '') {
    const id = normalizedGenomicId(genomic);
    const rowsOf = (allele) => {
        const rows = transcriptsFromRecoderAllele(allele);
        // RefSeq has no transcript accessions for mitochondrial genes; the
        // recoder fills the gap with ids of its own ("ATP6.1"). Its Ensembl
        // rows name real transcripts.
        const ensembl = rows.filter(t => /^ENST/i.test(t.transcript));
        return id.startsWith('chrmt:') && ensembl.length ? ensembl : rows;
    };
    for (const entry of data || []) {
        for (const allele of Object.values(entry || {})) {
            if (!allele || typeof allele !== 'object') continue;
            const ids = [].concat(allele.hgvsg || []).map(normalizedGenomicId);
            for (const spdi of [].concat(allele.spdi || [])) {
                if (assemblyFromNcAccession(spdi) !== 'GRCh37' && !isMitochondrialAccession(spdi)) continue;
                try { ids.push(normalizedGenomicId(convertSpdiToMyVariant(spdi))); } catch {}
            }
            if (id && ids.includes(id)) return rowsOf(allele);
        }
    }
    // No allele is spelled the way `genomic` is. A name (c., p.) can come back
    // as several alleles, and only the id says which is which — but a genomic
    // query has one allele in the answer, its own, and the caller has already
    // established `genomic` as that allele. An indel in a repeat is simply
    // written differently by each service: the record for m.3271del is filed
    // as g.3271del, Ensembl answers g.3273del, and its rows were discarded.
    if (id && isGenomicVariant(query)) {
        const own = selectRecoderAlleles(data, query);
        if (own.length === 1) return rowsOf(own[0]);
    }
    return [];
}

// The spelling-level half of the identity check. Synchronous and exact, so it
// can only rule on what a string comparison is able to: the allele-level half
// — two different spellings of an indel — is compareGenomicAlleles()'s job.
function assertResolvedVariantIdentity(query, resolved, annotation) {
    const requested = parseGenomicHgvs(query);
    const actual = parseGenomicHgvs(resolved);
    const queryId = normalizedGenomicId(query);
    const resolvedId = normalizedGenomicId(resolved);
    // Substitutions have one unambiguous coordinate/REF/ALT tuple. Indels can
    // legitimately move in repeats through authoritative HGVS normalisation,
    // so for those a differing spelling proves nothing either way.
    if (requested?.type === 'sub' && queryId !== resolvedId) {
        throw new Error('Variant identity mismatch: the resolved allele does not match the genomic input.');
    }
    // A MyVariant record has to be filed under the resolved allele. The
    // placeholder built when MyVariant holds no record is filed under the
    // QUERY instead, and the query is by definition the allele that was asked
    // for — treating that as "a different allele" is what refused every indel
    // Ensembl re-spelled (ins → dup, 3' shifts) and MyVariant does not index.
    const annotationId = normalizedGenomicId(annotation?._id);
    if (actual && annotationId && annotationId !== resolvedId && annotationId !== queryId) {
        throw new Error('Variant identity mismatch: annotation belongs to a different genomic allele.');
    }
}

function normalizedGenomicId(value) {
    const raw = String(value || '').trim();
    // The mitochondrial accession is the same sequence in both builds, and its
    // HGVS is written "m." — Ensembl answers "NC_012920.1:m.8993T>G".
    const mito = mitochondrialToChr(raw);
    // MyVariant IDs are GRCh37. Never compare a GRCh38 NC_ coordinate as hg19.
    if (!mito && /^NC_/i.test(raw) && assemblyFromNcAccession(raw) !== 'GRCh37') return '';
    const hgvs = mito || (/^NC_/i.test(raw) ? ncGenomicToChr(raw) : raw);
    if (!isGenomicVariant(hgvs || '')) return '';
    // One chromosome, one name. "7:g." is "chr7:g.", and UCSC's chrM is the
    // chrMT of Ensembl and MyVariant — a mitochondrial variant typed the hg19
    // way ("M 8993 T G") resolved to chrMT:g.8993T>G and was then refused as a
    // different allele from chrM:g.8993T>G.
    return hgvs.toLowerCase().replace(/\s/g, '')
        .replace(/^(?:chr)?(\d{1,2}|x|y|mt?):g\./, (match, chrom) => `chr${chrom === 'm' ? 'mt' : chrom}:g.`);
}

function hitMatchesVariantQuery(hit, identifier, expectedGenomic = '') {
    if (!hit) return false;
    const hitId = normalizedGenomicId(hit._id);
    const expected = normalizedGenomicId(expectedGenomic);
    if (expected && hitId !== expected) return false;
    const genomic = normalizedGenomicId(identifier);
    if (genomic) return hitId === genomic;
    const intent = parseMyVariantQueryIntent(identifier);
    if (/^rs\d+$/i.test(identifier)) {
        return [].concat(hit.dbsnp?.rsid || []).some(rs => String(rs).toLowerCase() === identifier.toLowerCase());
    }
    if (!intent.gene || (!intent.cdnaTarget && !intent.proteinTarget)) return false;
    const accession = /^(?:N[MRP]_|ENS[TP]|LRG_)/i.test(intent.gene) ? intent.gene : '';
    if (!accession && !getHitGenesUpper(hit).has(intent.gene)) return false;
    if (intent.cdnaTarget) {
        const values = extractCdnaNotationsFromHit(hit).concat([].concat(hit.clinvar?.hgvs?.coding || []));
        // snpEff carries its accession separately from hgvs_c.
        for (const ann of [].concat(hit.snpeff?.ann || [])) {
            if (ann.feature_id && ann.hgvs_c) values.push(`${ann.feature_id}:${ann.hgvs_c}`);
        }
        return values.some(value => {
            const h = splitTranscriptHgvs(value);
            return h.change.toLowerCase() === intent.cdnaTarget
                && (!accession || sameTranscript(accession, h.transcript));
        });
    }
    const target = intent.proteinTarget.triple || intent.proteinTarget.single;
    return extractProteinNotationsFromHit(hit).concat([].concat(hit.clinvar?.hgvs?.protein || []))
        .some(value => {
            const h = splitTranscriptHgvs(value);
            return (!accession || sameTranscript(accession, h.transcript))
                && sameProteinChange(parseProteinChange(h.change), parseProteinChange(target));
        });
}

/*
 * How strongly a matching hit can claim to be THE variant a query names.
 *
 * A gene symbol does not choose a transcript, and c./p. numbering differs from
 * one transcript to the next. "BRCA1 c.5266dup" is c.5266dup on SOME RefSeq
 * transcript for six different ClinVar variants; five of them are not the
 * 5382insC founder mutation everyone typing that means, and whichever came
 * first in MyVariant's search ranking used to be presented as the answer
 * (ClinVar 266551, which on the standard transcript is c.5389dup).
 *
 * ClinVar's preferred name is written on the transcript the field treats as
 * standard (MANE Select), so a hit ClinVar itself names this way outranks one
 * that only matches on an alternative transcript. Failing that, prefer the
 * lowest-numbered NM_ the change matched on — the same fallback
 * selectCanonicalTranscript uses when MANE is unknown.
 *
 * Returns a tuple compared left to right, larger first.
 */
function variantNameRank(hit, identifier) {
    const intent = parseMyVariantQueryIntent(identifier);
    const names = [].concat(hit?.clinvar?.rcv || []).map(rcv => rcv?.preferred_name).filter(Boolean).map(String);
    if (intent.proteinTarget) {
        // "NM_004333.6(BRAF):c.1799T>A (p.Val600Glu)"
        const wanted = parseProteinChange(intent.proteinTarget.triple || intent.proteinTarget.single);
        const named = names.some(name => sameProteinChange(parseProteinChange((name.match(/\((p\.[^)]+)\)/) || [])[1]), wanted));
        return [named ? 1 : 0, 0, 0];
    }
    if (!intent.cdnaTarget) return [0, 0, 0];
    const wanted = normalizeCdnaForMatch(intent.cdnaTarget);
    const named = names.some(name => normalizeCdnaForMatch((name.match(/:\s*([cn]\.[^\s()]+)/) || [])[1]) === wanted);
    const values = [].concat(hit?.clinvar?.hgvs?.coding || []);
    for (const ann of [].concat(hit?.snpeff?.ann || [])) {
        if (ann?.feature_id && ann?.hgvs_c) values.push(`${ann.feature_id}:${ann.hgvs_c}`);
    }
    let lowestNm = Infinity;
    for (const value of values) {
        const h = splitTranscriptHgvs(value);
        const nm = h.transcript.match(/^NM_0*(\d+)/i);
        if (nm && h.change.toLowerCase() === intent.cdnaTarget) lowestNm = Math.min(lowestNm, Number(nm[1]));
    }
    return [named ? 1 : 0, Number.isFinite(lowestNm) ? 1 : 0, Number.isFinite(lowestNm) ? -lowestNm : 0];
}

// The transcript of ClinVar's preferred name for a hit, when that name is the
// coding change given: "NM_058195.4(CDKN2A):c.3G>C (p.Met1?)" → "NM_058195.4".
function clinvarNamedTranscript(hit, change) {
    const wanted = normalizeCdnaForMatch(change);
    for (const rcv of [].concat(hit?.clinvar?.rcv || [])) {
        const m = String(rcv?.preferred_name || '').match(/^(N[MR]_\d+\.\d+)\([^)]*\):\s*([cn]\.[^\s()]+)/);
        if (m && normalizeCdnaForMatch(m[2]) === wanted) return m[1];
    }
    return '';
}

// Every hit that is the variant `identifier` names, strongest claim first.
function rankMyVariantHits(hits, identifier, expectedGenomic = '') {
    const matches = (hits || []).filter(hit => hitMatchesVariantQuery(hit, identifier, expectedGenomic));
    const rank = new Map(matches.map(hit => [hit, variantNameRank(hit, identifier)]));
    matches.sort((a, b) => {
        const ra = rank.get(a);
        const rb = rank.get(b);
        for (let i = 0; i < ra.length; i++) {
            if (ra[i] !== rb[i]) return rb[i] - ra[i];
        }
        // Richer annotations may break ties only AFTER allele identity is established.
        return Number(Boolean(b.clinvar)) - Number(Boolean(a.clinvar));
    });
    return matches;
}

function selectMyVariantHit(hits, identifier, expectedGenomic = '') {
    return rankMyVariantHits(hits, identifier, expectedGenomic)[0] || null;
}

/*
 * An rsID names a site. When the site has several alternate alleles, which one
 * a lookup showed depended on the order Ensembl listed them in — rs113488022,
 * the rsID everyone uses for BRAF V600E, came back as V600A — and on Ensembl
 * getting round to listing them, which takes it 5 to 50 s; MyVariant had
 * answered at once.
 *
 * The alleles MyVariant files under the rsID are ordered by how well documented
 * each is: ClinVar submissions first, then how common it is. That is a guess at
 * which one was meant, so the caller says it is one and names the others.
 */
function rankRsidAlleles(hits) {
    const documented = (hit) => {
        const submissions = [].concat(hit?.clinvar || []).reduce((n, c) => n + [].concat(c?.rcv || []).length, 0);
        const frequency = Math.max(0, ...[hit?.gnomad_exome?.af?.af, hit?.gnomad_genome?.af?.af]
            .map(Number).filter(Number.isFinite));
        return [submissions, frequency];
    };
    return (hits || []).map((hit, index) => ({ hit, index, rank: documented(hit) }))
        .sort((a, b) => (b.rank[0] - a.rank[0]) || (b.rank[1] - a.rank[1]) || (a.index - b.index))
        .map(entry => entry.hit);
}

/*
 * The same question for a protein-level name. Ensembl gives every allele that
 * produces the protein change, in an order that changes from call to call; when
 * MyVariant holds a record for more than one, the first of them in that order
 * was shown. "KRAS Y64*" is TAC -> TAG or TAA, both on record: four calls gave
 * the alleles as G,A / G,A / A,G / A,G, and the page showed c.192C>G or c.192C>A
 * accordingly.
 *
 * Ordered by how well documented each is — ClinVar submissions, how common it
 * is, whether dbSNP has seen it — and, where that settles nothing, by the id,
 * so that the answer is at least the same every time. `tied` says the first
 * two could not be told apart that way. Takes and returns { id, record, ... }.
 */
function rankAllelesOnRecord(entries) {
    const documented = (record) => {
        const submissions = [].concat(record?.clinvar || []).reduce((n, c) => n + [].concat(c?.rcv || []).length, 0);
        const frequency = Math.max(0, ...[record?.gnomad_exome?.af?.af, record?.gnomad_genome?.af?.af]
            .map(Number).filter(Number.isFinite));
        return [submissions, frequency, record?.dbsnp?.rsid ? 1 : 0];
    };
    const ranked = (entries || []).map(entry => ({ entry, rank: documented(entry.record) }))
        .sort((a, b) => (b.rank[0] - a.rank[0]) || (b.rank[1] - a.rank[1]) || (b.rank[2] - a.rank[2])
            || String(a.entry.id).localeCompare(String(b.entry.id)));
    const tied = ranked.length > 1 && ranked[0].rank.every((value, i) => value === ranked[1].rank[i]);
    return { ranked: ranked.map(r => r.entry), tied };
}

// The genetic code (nuclear): codon -> amino acid, '*' for a stop.
const GENETIC_CODE = (() => {
    const bases = 'TCAG';
    const aminoAcids = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
    const table = {};
    let i = 0;
    for (const a of bases) for (const b of bases) for (const c of bases) table[a + b + c] = aminoAcids[i++];
    return table;
})();
const COMPLEMENT_BASE = { A: 'T', C: 'G', G: 'C', T: 'A' };

/*
 * The single-base changes that give a protein substitution named on a gene
 * symbol — from MyVariant's records of the residue, and the genetic code.
 *
 * Only Ensembl's recoder turned "KRAS p.Tyr64Ter" into alleles, and it is the
 * slowest thing this page asks: 3 to 17 s per name on the day this was
 * measured, with one name in three unanswered after 25 s. Such a lookup then
 * sat out four attempts — about 50 s — and came back with the codon alone.
 *
 * dbNSFP, which MyVariant carries, lists every non-synonymous single-base
 * change in the genome, with the residue it changes on each transcript, the
 * codon it is in and which base of it. Asked for the residue it answers in
 * half a second. Three things are read from its records:
 *
 *   1. Which codon the name means. A record counts where the residue has that
 *      number on a transcript the name may be counted on — MANE Select or
 *      MANE Plus Clinical of the gene named (`standard`; MECP2's T158M and
 *      R306C are on the latter). The number on ANY transcript used to count,
 *      though the record says which transcript each number is on: "TP53
 *      R202X" came out as p.Arg213Ter (which a fragment, ENST00000615910,
 *      numbers 202), "TP53 W53G" as p.Trp146Gly, "PDGFRA V367A" as
 *      p.Val607Ala (367 on a transcript of another gene the record is shared
 *      with). Found in review.
 *   2. Where its bases are. Each such record places one: its own position,
 *      which base of the codon it is, and — its reference base against the
 *      codon's — the strand.
 *   3. The reference codon. Which changes of it give the amino acid asked for
 *      then follows from the genetic code — not from what is listed. dbNSFP
 *      has no synonymous changes, and a record in two genes' reading frames
 *      names one of them only, so "the residue is listed, and no record gives
 *      this" proved nothing: "KRAS G12G" came with "No single-base change
 *      gives p.Gly12Gly", which three do.
 *
 * An allele is given only at a base of the codon that a record places. A base
 * none does — the third, wherever every change of it is silent — is not
 * assumed to follow the second: an intron may lie between.
 *
 * Mitochondrial genes are left to Ensembl: MyVariant files dbNSFP's chrM
 * records by another reference's positions than the rest of this page uses
 * (m.11778G>A, MT-ND4 R340H, is "chrMT:g.11779G>A" there), and the code is
 * not this one.
 *
 * `hits` is MyVariant's answer for the residue: gene, reference amino acid,
 * position — any new amino acid. Returns null when the records cannot say
 * (the gene's standard transcripts are not known; a change that gives the
 * amino acid lies at a base no record places; the records contradict the
 * code), and otherwise { alleles, residueKnown, codon }:
 *   alleles       the ids of the single-base changes that give this change
 *   residueKnown  the residue has this number on a standard transcript. Only
 *                 then does an empty list mean that no single base change
 *                 gives the protein change (p.Gly12Ter takes two); otherwise
 *                 the name is not in that numbering, and nothing is
 *                 concluded from it.
 *   codon         { chrom, start, end, bases, transcript }: the bases of the
 *                 codon that records place — all three, or the first two
 *                 (`bases`). null for a number that is two codons (MECP2's
 *                 306 on its two transcripts) and for a codon an intron
 *                 splits.
 */
function proteinSubstitutionAlleles(hits, gene, change, standard) {
    const symbol = String(gene || '').toUpperCase();
    // (dbNSFP writes a stop as X.)
    const code = aa => (aa === '*' ? 'X' : String(aa === undefined || aa === null ? '' : aa).toUpperCase());
    const ref = code(change && change.ref);
    const alt = code(change && change.alt);
    const pos = Number(change && change.pos);
    const list = value => [].concat(value === undefined || value === null ? [] : value);
    const bare = id => String(id || '').toUpperCase().replace(/\.\d+$/, '');
    const transcripts = new Set(list(standard).map(bare).filter(id => /^ENST\d+$/.test(id)));
    if (!transcripts.size) return null;
    const atResidue = aa => code(aa.ref) === ref && list(aa.pos).map(Number).includes(pos);

    // What each record at the residue says of its codon: on a standard
    // transcript (`placed`), or on a transcript the record does not name
    // (`unnamed`).
    const placed = [];
    const unnamed = [];
    let residueKnown = false;
    for (const hit of hits || []) {
        // (Nuclear chromosomes only: see above.)
        const id = String((hit && hit._id) || '').match(/^(chr(?:[0-9]{1,2}|X|Y)):g\.(\d+)([ACGT])>[ACGT]$/);
        const dbnsfp = hit && hit.dbnsfp;
        if (!id || !dbnsfp) continue;
        // dbnsfp.aa is one object — or several, where the variant lies in more
        // than one reading frame: MECP2's R306C is A301V in another. The
        // residue has to be right within ONE of them; MyVariant's search
        // matches across.
        list(dbnsfp.aa).filter(aa => aa && typeof aa === 'object').forEach((aa, frame) => {
            if (!atResidue(aa)) return;
            const positions = list(aa.pos).map(Number);
            // (codonpos and refcodon are listed per transcript, like pos; or once for all.)
            const per = (values, i) => (values.length === positions.length ? values[i] : values[0]);
            const reading = (i) => {
                const codonpos = Number(per(list(aa.codonpos), i));
                const refcodon = String(per(list(aa.refcodon), i) || '').toUpperCase();
                if (![1, 2, 3].includes(codonpos) || !/^[ACGT]{3}$/.test(refcodon)) return null;
                const base = refcodon[codonpos - 1];
                const strand = base === id[3] ? 1 : (base === COMPLEMENT_BASE[id[3]] ? -1 : 0);
                return strand ? { chrom: id[1], strand, refcodon, codonpos, position: Number(id[2]),
                    alt: list(aa.alt).map(code).includes(alt) ? String(hit._id) : '' } : null;
            };
            // The transcripts and genes a record names are those of its FIRST
            // amino-acid change, one for one with its positions.
            const ids = frame === 0 && dbnsfp.ensembl && !Array.isArray(dbnsfp.ensembl) ? list(dbnsfp.ensembl.transcriptid).map(bare) : [];
            const genes = list(dbnsfp.genename).map(name => String(name).toUpperCase());
            const named = frame === 0 && ids.length === positions.length && (genes.length === ids.length || genes.length === 1);
            positions.forEach((position, i) => {
                if (position !== pos) return;
                if (!named) {
                    unnamed.push(reading(i));
                } else if (transcripts.has(ids[i]) && (genes.length === 1 ? genes[0] : genes[i]) === symbol) {
                    residueKnown = true;
                    placed.push({ ...reading(i), transcript: ids[i], read: Boolean(reading(i)) });
                }
            });
        });
    }
    if (!residueKnown) return { alleles: [], residueKnown: false, codon: null };

    // One codon per standard transcript (MANE Select first); the same one for
    // both, as a rule.
    const codons = new Map();
    for (const transcript of Array.from(transcripts).filter(id => placed.some(entry => entry.transcript === id))) {
        const readings = placed.filter(entry => entry.transcript === transcript && entry.read);
        if (!readings.length) return null;
        const { chrom, strand, refcodon } = readings[0];
        const bases = {};
        for (const entry of readings) {
            if (entry.chrom !== chrom || entry.strand !== strand || entry.refcodon !== refcodon) return null;
            if (bases[entry.codonpos] !== undefined && bases[entry.codonpos] !== entry.position) return null;
            bases[entry.codonpos] = entry.position;
        }
        const key = JSON.stringify([chrom, strand, refcodon, bases]);
        if (!codons.has(key)) codons.set(key, { chrom, strand, refcodon, bases, transcript, listed: [] });
        codons.get(key).listed.push(...readings.map(entry => entry.alt).filter(Boolean));
    }
    // A record that names no transcript places a base of a codon it fits:
    // same strand, same reference codon, and next to a base already placed.
    for (const entry of unnamed.filter(Boolean)) {
        for (const codon of codons.values()) {
            if (entry.chrom !== codon.chrom || entry.strand !== codon.strand || entry.refcodon !== codon.refcodon) continue;
            const fits = [1, 2, 3].some(c => codon.bases[c] !== undefined
                && entry.position === codon.bases[c] + codon.strand * (entry.codonpos - c));
            if (!fits || (codon.bases[entry.codonpos] !== undefined && codon.bases[entry.codonpos] !== entry.position)) continue;
            codon.bases[entry.codonpos] = entry.position;
            if (entry.alt) codon.listed.push(entry.alt);
        }
    }

    const alleles = new Set();
    for (const codon of codons.values()) {
        if (code(GENETIC_CODE[codon.refcodon]) !== ref) return null;
        const mine = new Set();
        for (const c of [1, 2, 3]) {
            for (const base of 'ACGT') {
                if (base === codon.refcodon[c - 1]) continue;
                const changed = codon.refcodon.slice(0, c - 1) + base + codon.refcodon.slice(c);
                if (code(GENETIC_CODE[changed]) !== alt) continue;
                // A change that gives it, at a base no record places: not known.
                if (codon.bases[c] === undefined) return null;
                const genomic = letter => (codon.strand === 1 ? letter : COMPLEMENT_BASE[letter]);
                mine.add(`${codon.chrom}:g.${codon.bases[c]}${genomic(codon.refcodon[c - 1])}>${genomic(base)}`);
            }
        }
        // (What dbNSFP lists for the change must be among them.)
        if (codon.listed.some(id => !mine.has(id))) return null;
        mine.forEach(id => alleles.add(id));
    }

    let codon = null;
    if (codons.size === 1) {
        const only = Array.from(codons.values())[0];
        const at = [1, 2, 3].filter(c => only.bases[c] !== undefined);
        const first = only.bases[at[0]] - only.strand * (at[0] - 1);
        // (Bases an intron separates are not one span.)
        if (at.every(c => only.bases[c] === first + only.strand * (c - 1))) {
            const positions = at.map(c => only.bases[c]);
            const start = Math.min(...positions);
            const end = Math.max(...positions);
            codon = { chrom: only.chrom, start, end, bases: end - start + 1, transcript: only.transcript };
        }
    }
    return { alleles: Array.from(alleles).sort(), residueKnown: true, codon };
}

// What to ask MyVariant for that: every non-synonymous single-base change at
// the residue. '' when the gene or the change is not something to ask about.
function proteinResidueQuery(gene, change) {
    const symbol = String(gene || '').trim();
    const ref = change && (change.ref === '*' ? 'X' : String(change.ref || '').toUpperCase());
    if (!/^[A-Za-z][A-Za-z0-9-]*$/.test(symbol) || /^MT-/i.test(symbol) || !/^[A-Z]$/.test(ref || '')
        || !change || !Number.isInteger(change.pos) || change.pos < 1) return '';
    return `dbnsfp.genename:${symbol} AND dbnsfp.aa.ref:${ref} AND dbnsfp.aa.pos:${change.pos}`;
}

/*
 * The transcripts a protein-level name typed on `gene` may be counted on, as
 * Ensembl ids: MANE Select — RefSeq Select where the gene has no transcript so
 * tagged — and MANE Plus Clinical (see fetchClinicalTranscripts). [] for a gene
 * that has none; null when NCBI could not say in time.
 */
async function fetchStandardEnsemblTranscripts(gene, fetchClinical = fetchClinicalTranscripts) {
    try {
        const clinical = await settledWithin(Promise.resolve().then(() => fetchClinical(gene)),
            API_TIMEOUT_MS.proteinAlleles, 'NCBI did not list the gene\'s transcripts in time');
        return clinical ? clinical.ensembl : null;
    } catch {
        return null;
    }
}

// Never throws to no purpose: a failed request is "not known", which leaves
// the name to Ensembl as before.
async function fetchProteinSubstitutionAlleles(gene, change, fetchStandard = fetchStandardEnsemblTranscripts) {
    const q = proteinResidueQuery(gene, change);
    if (!q) return null;
    const url = `https://myvariant.info/v1/query?q=${encodeURIComponent(q)}`
        + '&fields=dbnsfp.genename,dbnsfp.aa.ref,dbnsfp.aa.alt,dbnsfp.aa.pos,dbnsfp.aa.codonpos,dbnsfp.aa.refcodon,dbnsfp.ensembl.transcriptid&size=60';
    const [response, standard] = await Promise.all([
        fetchWithTimeout(url, {}, API_TIMEOUT_MS.proteinAlleles),
        fetchStandard(gene)
    ]);
    if (!response.ok || !standard) return null;
    const data = await response.json();
    // A list cut short is not a list: a base of the codon may be among what
    // was left out. (Nine single-base changes a codon; over 38 residues of
    // genes with many transcripts the longest answer was 20 records.)
    const hits = (data && Array.isArray(data.hits)) ? data.hits : [];
    if (Number(data && data.total) > hits.length) return null;
    return proteinSubstitutionAlleles(hits, gene, change, standard);
}

// Those alleles in the shape the recoder's answer has, for the code that turns
// an answer into candidates (see fetchVariationServicesRecoder for the other
// stand-in). No transcript rows: VEP supplies them once the allele is chosen.
function recoderShapedFromAlleles(query, alleles) {
    const data = [Object.fromEntries(alleles.map(id => [id, { input: query, myvariant: [id] }]))];
    data.__fromRecords = true;
    return data;
}

/*
 * The alleles of a name that MyVariant could not be asked about, one spelling
 * of each. `candidates` are the spellings asked about, `records` what came for
 * each (null: none), `failed` the spellings whose request failed, `alleleOf`
 * which allele a spelling is of. An allele one of whose spellings came with a
 * record has been asked about.
 */
function allelesNotAskedAbout(candidates, records, failed, alleleOf = id => id) {
    const withRecord = new Set((candidates || []).filter((candidate, i) => records && records[i]).map(alleleOf));
    const unasked = new Map();
    for (const id of failed || []) {
        if (!withRecord.has(alleleOf(id)) && !unasked.has(alleleOf(id))) unasked.set(alleleOf(id), id);
    }
    return Array.from(unasked.values()).sort();
}

// What the page shows and passes on as "Ensembl's recoder result": Ensembl's
// own answer, or — where something stands in its place — a line saying whose
// it is. The stand-ins have the answer's shape, and were shown under Ensembl's
// name. (Found in review.)
function ensemblRecoderAnswer(data) {
    return data && !data.__fromRecords && !data.__vsFallback ? data : null;
}
function recoderPaneText(used, ensembl) {
    const own = ensemblRecoderAnswer(used) || ensemblRecoderAnswer(ensembl);
    try {
        if (own) return JSON.stringify(own, null, 2);
        if (used && used.__fromRecords) {
            return 'Ensembl\'s recoder was not waited for. MyVariant lists the single-base changes that give this protein change:\n'
                + JSON.stringify(Object.keys(used[0] || {}), null, 2);
        }
        if (used && used.__vsFallback) {
            return 'Ensembl\'s recoder had not answered. The variant was placed by NCBI Variation Services:\n' + JSON.stringify(used, null, 2);
        }
    } catch {
        // (nothing to show)
    }
    return '';
}

// Query MyVariant.info by rsID or other variant identifier. Returns the best matching hit when possible.
async function queryMyVariantById(identifier, expectedGenomic = '') {
    return (await searchMyVariant(identifier, expectedGenomic))[0] || null;
}

// All of MyVariant's records for the variant `identifier` names, best first.
async function searchMyVariant(identifier, expectedGenomic = '') {
    const encoded = encodeURIComponent(identifier);
    const url = `https://myvariant.info/v1/query?q=${encoded}&size=20`;
    const response = await fetchWithRetry(url, {}, API_TIMEOUT_MS.myvariant, {
        attempts: 2,
        onAttempt: ({ attempt, attempts }) => LookupProgress.attempt('myvariant', attempt, attempts)
    });
    if (!response.ok) {
        const text = await response.text();
        const err = new Error(`MyVariant.info query request failed (${response.status}): ${text}`);
        err.status = response.status;
        err.retryable = RETRYABLE_HTTP_STATUS.has(response.status);
        throw err;
    }
    const data = await response.json();
    const matches = rankMyVariantHits(data?.hits, identifier, expectedGenomic);
    // Everything the search returned, matching or not (see transcriptsWithReferenceBase).
    matches.raw = Array.isArray(data?.hits) ? data.hits : [];
    return matches;
}

// Build summary table rows from annotation object.
function buildSummary(annotation, variant) {
    const rows = [];
    // Variant ID
    rows.push({ name: 'Variant ID', value: annotation._id || variant });
    // Genes: collect from various sources
    const geneNames = new Set();
    // cadd.gene.genename may be string or object
    if (annotation.cadd?.gene) {
        const gname = annotation.cadd.gene.genename || annotation.cadd.gene.symbol;
        if (gname) geneNames.add(gname);
    }
    if (annotation.dbnsfp?.genename) {
        geneNames.add(annotation.dbnsfp.genename);
    }
    // MyVariant keeps ONE of the genes ClinVar lists, and not always the one
    // the variant is in. ClinVar's preferred name states the gene it describes
    // the variant in, so that one goes first.
    //
    // For the mitochondrial genome ClinVar's gene list is whatever submitters
    // sent (26 genes for m.8993T>G), so the one MyVariant keeps is close to
    // arbitrary — MT-ATP8 for that MT-ATP6 variant, MT-ND1 for m.1555A>G in
    // MT-RNR1. There it is only used when nothing computed from the position
    // (CADD, above) has named a gene.
    const mitochondrial = normalizedGenomicId(annotation._id || variant).startsWith('chrmt:');
    if (annotation.clinvar && !(mitochondrial && geneNames.size > 0)) {
        const named = clinvarPreferredGene(annotation.clinvar);
        if (named) geneNames.add(named);
        if (annotation.clinvar.gene?.symbol) geneNames.add(annotation.clinvar.gene.symbol);
    }
    if (annotation.civic?.gene?.name) {
        geneNames.add(annotation.civic.gene.name);
    }
    // Extract gene symbols from dbsnp gene list when available
    if (annotation.dbsnp?.gene) {
        const dbsnpGenes = Array.isArray(annotation.dbsnp.gene) ? annotation.dbsnp.gene : [annotation.dbsnp.gene];
        for (const g of dbsnpGenes) {
            if (g?.symbol) geneNames.add(g.symbol);
            else if (g?.genename) geneNames.add(g.genename);
        }
    }
    // Extract gene names from snpEff annotations
    if (annotation.snpeff?.ann) {
        const annList = Array.isArray(annotation.snpeff.ann) ? annotation.snpeff.ann : [annotation.snpeff.ann];
        for (const ann of annList) {
            if (ann?.genename) geneNames.add(ann.genename);
            else if (ann?.gene_name) geneNames.add(ann.gene_name);
        }
    }
    // unify genes, join with comma
    if (geneNames.size > 0) {
        rows.push({ name: 'Gene(s)', value: Array.from(geneNames).join(', ') });
    }
    // Type
    const type = annotation.cadd?.annotype || annotation.dbsnp?.vartype || annotation.type;
    if (type) rows.push({ name: 'Variant Type', value: type });
    // Consequence or effect
    const consequence = annotation.cadd?.consequence || annotation.exac?.functional_annotation;
    if (consequence) rows.push({ name: 'Consequence', value: consequence });
    // ClinVar significance
    let clinSig;
    if (annotation.clinvar?.rcv) {
        // rcv can be array or single object. Extract the clinical_significance field.
        const rcv = annotation.clinvar.rcv;
        const sigs = [];
        const extractSig = (rc) => {
            if (!rc) return;
            // rcv entries may define clinical_significance as a string or object. Prefer description when available.
            let cs = rc.clinical_significance;
            if (cs) {
                if (typeof cs === 'object' && cs.description) {
                    sigs.push(cs.description);
                } else {
                    sigs.push(cs);
                }
            }
        };
        if (Array.isArray(rcv)) {
            rcv.forEach(extractSig);
        } else if (typeof rcv === 'object') {
            extractSig(rcv);
        }
        if (sigs.length > 0) clinSig = Array.from(new Set(sigs.filter(Boolean))).join(', ');
    }
    // If no significance extracted from RCV, fall back to top-level clinical_significance
    if (!clinSig && annotation.clinvar) {
        let top = annotation.clinvar.clinical_significance;
        if (top) {
            // clinical_significance may be an object with description, a string, or an array
            if (typeof top === 'object' && top.description) {
                top = top.description;
            }
            if (Array.isArray(top)) {
                const unique = Array.from(new Set(top.filter(Boolean)));
                if (unique.length > 0) clinSig = unique.join(', ');
            } else {
                clinSig = String(top);
            }
        }
    }
    if (clinSig) rows.push({ name: 'Clinical Significance', value: clinSig });
    // PolyPhen prediction
    const polyphenPred = annotation.dbnsfp?.polyphen2?.hdiv?.pred;
    if (polyphenPred) rows.push({ name: 'PolyPhen2 Prediction', value: polyphenPred });
    // SIFT prediction
    const siftPred = annotation.dbnsfp?.sift?.pred;
    if (siftPred) rows.push({ name: 'SIFT Prediction', value: siftPred });
    // CADD phred score
    const caddPhred = annotation.cadd?.phred;
    if (caddPhred !== undefined) rows.push({ name: 'CADD Phred', value: caddPhred });
    return rows;
}

// Build a structured details view from the annotation object. Returns an array of
// category objects, each with a title and an array of {name, value} pairs.
function buildDetailsData(annotation, rawInput, gVariant) {
    const details = [];
    // Basic genomic details
    const basic = {};
    // Chromosome
    basic['Chromosome'] = annotation.chrom || annotation.cadd?.chrom || annotation.dbsnp?.chrom || '';
    // Genomic positions (hg19, hg38)
    if (annotation.hg19 || annotation.dbsnp?.hg19 || annotation.cadd?.pos) {
        if (annotation.hg19) {
            basic['hg19 Position'] = `${annotation.hg19.start}${annotation.hg19.end && annotation.hg19.end !== annotation.hg19.start ? '-' + annotation.hg19.end : ''}`;
        } else if (annotation.dbsnp?.hg19) {
            const start = annotation.dbsnp.hg19.start;
            const end = annotation.dbsnp.hg19.end;
            basic['hg19 Position'] = `${start}${end && end !== start ? '-' + end : ''}`;
        }
        if (annotation.hg38) {
            basic['hg38 Position'] = `${annotation.hg38.start}${annotation.hg38.end && annotation.hg38.end !== annotation.hg38.start ? '-' + annotation.hg38.end : ''}`;
        } else if (annotation.dbsnp?.hg38) {
            const start = annotation.dbsnp.hg38.start;
            const end = annotation.dbsnp.hg38.end;
            basic['hg38 Position'] = `${start}${end && end !== start ? '-' + end : ''}`;
        }
    }
    // Exon information
    if (annotation.cadd?.exon) basic['Exon'] = annotation.cadd.exon;
    // HGVS cDNA/protein from dbNSFP if available
    if (annotation.dbnsfp?.hgvsc) {
        basic['HGVS cDNA'] = Array.isArray(annotation.dbnsfp.hgvsc) ? annotation.dbnsfp.hgvsc.join(', ') : annotation.dbnsfp.hgvsc;
    }
    if (annotation.dbnsfp?.hgvsp) {
        basic['HGVS protein'] = Array.isArray(annotation.dbnsfp.hgvsp) ? annotation.dbnsfp.hgvsp.join(', ') : annotation.dbnsfp.hgvsp;
    }
    if (Object.keys(basic).length > 0) {
        details.push({ title: 'Genomic Details', items: basic });
    }

    // ClinVar section
    if (annotation.clinvar) {
        const clin = {};
        // Overall significance if present
        if (annotation.clinvar.clinical_significance?.description) {
            clin['Clinical Significance'] = annotation.clinvar.clinical_significance.description;
        }
        // Variation ID
        if (annotation.clinvar.variant_id) {
            clin['ClinVar Variant ID'] = annotation.clinvar.variant_id;
        }
        // RCV accessions and conditions
        const conditions = new Set();
        const sigs = new Set();
        const reviewStatuses = new Set();
        if (annotation.clinvar.rcv) {
            const rcv = annotation.clinvar.rcv;
            const entries = Array.isArray(rcv) ? rcv : [rcv];
            entries.forEach(rc => {
                // Condition names
                const conds = rc.conditions?.name || rc.conditions?.name_normalized || rc.conditions?.trait;
                if (conds) {
                    if (Array.isArray(conds)) conds.forEach(c => conditions.add(c));
                    else conditions.add(conds);
                }
                // Clinical significance
                const desc = rc.clinical_significance?.description || rc.clinical_significance;
                if (desc) {
                    if (Array.isArray(desc)) desc.forEach(d => sigs.add(d)); else sigs.add(desc);
                }
                // Review status
                if (rc.review_status) reviewStatuses.add(rc.review_status);
            });
        }
        if (conditions.size > 0) clin['Condition(s)'] = Array.from(conditions).join(', ');
        if (sigs.size > 0) clin['Significance'] = Array.from(sigs).join(', ');
        if (reviewStatuses.size > 0) clin['Review Status'] = Array.from(reviewStatuses).join(', ');
        if (Object.keys(clin).length > 0) {
            details.push({ title: 'ClinVar', items: clin });
        }
    }

    // CADD details
    if (annotation.cadd) {
        const cadd = {};
        if (annotation.cadd.phred !== undefined) cadd['CADD Phred'] = annotation.cadd.phred;
        if (annotation.cadd.rawscore !== undefined) cadd['CADD Raw Score'] = annotation.cadd.rawscore;
        if (annotation.cadd.consequence) cadd['Consequence'] = annotation.cadd.consequence;
        if (annotation.cadd.consdetail) cadd['Detailed Consequence'] = annotation.cadd.consdetail;
        if (Object.keys(cadd).length > 0) details.push({ title: 'CADD', items: cadd });
    }

    // Functional prediction scores from dbNSFP
    if (annotation.dbnsfp) {
        const preds = {};
        const addPred = (label, obj, predKey = 'pred', scoreKey = 'score', catKey = 'cat', valKey = 'val') => {
            if (!obj) return;
            let pred = '';
            // Some fields like polyphen2 have hdiv and hvar sub-objects
            if (obj.hdiv) {
                const hdiv = obj.hdiv;
                pred += `HDIV: ${hdiv.pred || hdiv.cat || ''}`;
                if (hdiv.score || hdiv.val) pred += ` (${hdiv.score !== undefined ? hdiv.score : hdiv.val})`;
                const hvar = obj.hvar;
                if (hvar) {
                    pred += `; HVAR: ${hvar.pred || hvar.cat || ''}`;
                    if (hvar.score || hvar.val) pred += ` (${hvar.score !== undefined ? hvar.score : hvar.val})`;
                }
            } else {
                const p = obj[predKey] || obj[catKey];
                const s = obj[scoreKey] !== undefined ? obj[scoreKey] : obj[valKey];
                if (p !== undefined) {
                    pred += String(p);
                    if (s !== undefined) pred += ` (${s})`;
                }
            }
            if (pred) preds[label] = pred;
        };
        addPred('SIFT', annotation.dbnsfp.sift);
        addPred('PolyPhen2', annotation.dbnsfp.polyphen2);
        addPred('ClinPred', annotation.dbnsfp.clinpred);
        addPred('MutationTaster', annotation.dbnsfp.mutationtaster);
        addPred('MutationAssessor', annotation.dbnsfp.mutationassessor);
        addPred('FATHMM', annotation.dbnsfp.fathmm);
        addPred('LRT', annotation.dbnsfp.lrt);
        addPred('PROVEAN', annotation.dbnsfp.provean);
        addPred('PrimateAI', annotation.dbnsfp.primateai);
        addPred('DANN', annotation.dbnsfp.dann);
        addPred('Deleteriousness (BayesDel)', annotation.dbnsfp.bayesdel?.no_af);

        // Attempt to add AlphaMissense prediction if available. Some MyVariant.info annotations store
        // AlphaMissense under different keys. Try to detect common patterns.
        if (annotation.dbnsfp) {
            // Some fields may appear as alphamissense_pred (single prediction) or nested objects
            if (annotation.dbnsfp.alphamissense_pred) {
                const val = annotation.dbnsfp.alphamissense_pred;
                preds['AlphaMissense'] = Array.isArray(val) ? Array.from(new Set(val)).join(',') : String(val);
            } else if (annotation.dbnsfp.alphamissense) {
                const am = annotation.dbnsfp.alphamissense;
                let val;
                if (typeof am === 'string') {
                    val = am;
                } else {
                    // Try to read .pred or .cat
                    val = am.pred || am.cat || am.value;
                }
                if (val !== undefined) {
                    if (Array.isArray(val)) {
                        val = val.filter(Boolean);
                        val = Array.from(new Set(val.map(String)));
                        preds['AlphaMissense'] = val.join(',');
                    } else {
                        // If comma-separated string, deduplicate
                        const parts = String(val).split(/[,;\s]+/).filter(Boolean);
                        preds['AlphaMissense'] = Array.from(new Set(parts)).join(',');
                    }
                }
            } else if (annotation.dbnsfp['alpha_missense']) {
                const am = annotation.dbnsfp['alpha_missense'];
                let val = am.pred || am.cat || am.value || am;
                if (val !== undefined) {
                    if (Array.isArray(val)) {
                        val = val.filter(Boolean);
                        val = Array.from(new Set(val.map(String)));
                        preds['AlphaMissense'] = val.join(',');
                    } else {
                        const parts = String(val).split(/[,;\s]+/).filter(Boolean);
                        preds['AlphaMissense'] = Array.from(new Set(parts)).join(',');
                    }
                }
            }
        }
        if (Object.keys(preds).length > 0) details.push({ title: 'Functional Predictions', items: preds });
    }

    // Allele frequencies from dbSNP (exac/gnomad)
    if (annotation.dbsnp?.alleles) {
        const freqs = {};
        annotation.dbsnp.alleles.forEach(a => {
            const allele = a.allele;
            if (a.freq) {
                const parts = [];
                if (a.freq.exac !== undefined) parts.push(`ExAC: ${a.freq.exac}`);
                if (a.freq.gnomad_exomes !== undefined) parts.push(`gnomAD exomes: ${a.freq.gnomad_exomes}`);
                if (a.freq.gnomad_genomes !== undefined) parts.push(`gnomAD genomes: ${a.freq.gnomad_genomes}`);
                if (parts.length > 0) freqs[`Allele ${allele}`] = parts.join('; ');
            }
        });
        if (Object.keys(freqs).length > 0) details.push({ title: 'Allele Frequencies', items: freqs });
    }

    // COSMIC mutation
    if (annotation.cosmic) {
        const cosmic = {};
        if (annotation.cosmic.cosmic_id) cosmic['COSMIC ID'] = annotation.cosmic.cosmic_id;
        if (annotation.cosmic.tumor_site) cosmic['Tumor Site'] = annotation.cosmic.tumor_site;
        if (annotation.cosmic.mut_freq !== undefined) cosmic['Mutation Frequency'] = annotation.cosmic.mut_freq;
        if (Object.keys(cosmic).length > 0) details.push({ title: 'COSMIC', items: cosmic });
    }

    // UniProt entries
    if (annotation.dbnsfp?.uniprot) {
        const upEntries = annotation.dbnsfp.uniprot;
        const uniprot = {};
        if (Array.isArray(upEntries)) {
            const accs = upEntries.map(u => u.acc || u.entry).filter(Boolean);
            if (accs.length > 0) uniprot['UniProt'] = accs.join(', ');
        }
        if (Object.keys(uniprot).length > 0) details.push({ title: 'UniProt', items: uniprot });
    }

    // gnomAD frequencies and link
    {
        const gnomad = {};
        // Helper to convert values that may be nested objects into a readable string
        const formatGnomadValue = (val) => {
            if (val === null || val === undefined) return val;
            // If the value is an object (e.g. allele-specific values), join key:value pairs
            if (typeof val === 'object') {
                const parts = [];
                for (const [allele, v] of Object.entries(val)) {
                    parts.push(`${allele}: ${v}`);
                }
                return parts.join(', ');
            }
            return val;
        };
        // Helper to add allele frequency and counts
        const addGnomadFields = (obj, prefix) => {
            if (!obj) return;
            if (obj.af !== undefined) gnomad[`${prefix} AF`] = formatGnomadValue(obj.af);
            if (obj.ac !== undefined) gnomad[`${prefix} AC`] = formatGnomadValue(obj.ac);
            if (obj.an !== undefined) gnomad[`${prefix} AN`] = formatGnomadValue(obj.an);
        };
        // Common gnomAD field names seen in MyVariant
        addGnomadFields(annotation.gnomad_exome, 'Exome');
        addGnomadFields(annotation.gnomad_genome, 'Genome');
        addGnomadFields(annotation.gnomad_exomes, 'Exome');
        addGnomadFields(annotation.gnomad_genomes, 'Genome');
        // Some annotations may use a top-level gnomad object
        addGnomadFields(annotation.gnomad, 'gnomAD');
        // Build link to gnomAD browser. Prefer raw token input so indels
        // still link to a useful region/variant view even without MyVariant hits.
        const url = buildGnomadVariantUrl(rawInput, gVariant, annotation._id, annotation.vcf);
        if (url) {
            gnomad['gnomAD Link'] = { html: `<a href="${url}" target="_blank" rel="noopener noreferrer">View on gnomAD</a>` };
        }
        if (Object.keys(gnomad).length > 0) details.push({ title: 'gnomAD', items: gnomad });
    }

    // CIViC annotation
    // MyVariant previously provided a `civic` object, but recent releases use the `cgi` array for CIViC evidence.
    if (annotation.civic || annotation.cgi) {
        // If a legacy `civic` object exists and is not an array, preserve the existing behaviour.
        if (annotation.civic && typeof annotation.civic === 'object' && !Array.isArray(annotation.civic)) {
            const civic = {};
            const c = annotation.civic;
            if (c.gene && c.gene.name) civic['Gene'] = c.gene.name;
            if (c.variant && c.variant.name) civic['Variant'] = c.variant.name;
            if (c.variant_id !== undefined) civic['CIViC Variant ID'] = c.variant_id;
            if (c.entrez_id !== undefined) civic['Entrez ID'] = c.entrez_id;
            if (c.evidence_items && Array.isArray(c.evidence_items)) civic['Evidence Items'] = c.evidence_items.length;
            if (c.evidence_level) civic['Evidence Level'] = c.evidence_level;
            if (c.source && c.source.url) {
                const srcUrl = safeUrl(c.source.url);
                if (srcUrl) civic['CIViC Source'] = { html: `<a href="${escapeHtml(srcUrl)}" target="_blank" rel="noopener noreferrer">${escapeHtml(c.source.url)}</a>` };
            }
            if (Object.keys(civic).length > 0) details.push({ title: 'CIViC', items: civic });
        } else {
            // Use whichever array of evidence entries is available (annotation.cgi or annotation.civic if array)
            const entries = Array.isArray(annotation.cgi) ? annotation.cgi : (Array.isArray(annotation.civic) ? annotation.civic : []);
            if (entries.length > 0) {
                const geneNames = new Set();
                const proteinChanges = new Set();
                const evidenceLevels = new Set();
                const drugs = new Set();
                entries.forEach(item => {
                    if (item.gene) geneNames.add(item.gene);
                    if (item.protein_change) proteinChanges.add(item.protein_change);
                    if (item.evidence_level) evidenceLevels.add(item.evidence_level);
                    if (item.drug) drugs.add(item.drug);
                });
                const civic = {};
                if (geneNames.size > 0) civic['Gene(s)'] = Array.from(geneNames).join(', ');
                if (proteinChanges.size > 0) civic['Protein Change(s)'] = Array.from(proteinChanges).join(', ');
                if (drugs.size > 0) civic['Drug(s)'] = Array.from(drugs).join(', ');
                if (evidenceLevels.size > 0) civic['Evidence Level(s)'] = Array.from(evidenceLevels).join(', ');
                civic['Evidence Items'] = entries.length;
                if (geneNames.size > 0) {
                    const encodedGene = encodeURIComponent(Array.from(geneNames)[0]);
                    const civicUrl = `https://civicdb.org/genes/${encodedGene}`;
                    civic['CIViC Gene Page'] = { html: `<a href="${civicUrl}" target="_blank" rel="noopener noreferrer">View gene in CIViC</a>` };
                }
                if (Object.keys(civic).length > 0) details.push({ title: 'CIViC', items: civic });
            }
        }
    }
    return details;
}

// Named (rather than registered inline) so the registration below can be
// skipped in Node, where the test suite imports this file for its helpers.
const initVariantSearchUi = () => {
    // Holds a triple‑coded protein change parsed from the user's query (e.g. VAL600GLU).
    // This will be used to help select the canonical variant and to build search queries.
    let targetProtGlobal = null;
    // Holds the cDNA change parsed from the user's query (e.g. c.178_186del). Used to prioritise
    // candidate genomic variants returned by the variant recoder.
    let targetCdnaGlobal = null;
    // Holds a list of transcript annotations (transcript ID, cDNA, protein) fetched via the Ensembl variant recoder.
    // This will be populated when the user submits a variant and used to build the transcripts list in the variant card.
    let transcriptsFromRecoder = [];
    // Raw variant_recoder response from the most recent call, keyed by the query
    // it answered. getTranscriptsList() runs at the start of every lookup, and
    // the pipeline used to call fetchVariantRecoder AGAIN for the same query a
    // moment later — a duplicated 12s-class (40s+ cold) Ensembl round-trip on
    // most non-genomic lookups. Cache both success and failure so the second
    // consumer reuses the answer instead of re-asking (or re-retrying) Ensembl.
    let lastRecoderResult = { query: null, data: null, error: null };


    /**
     * Fetch transcripts for a given variant using the Ensembl variant recoder. Returns an array of
     * objects with transcript, cDNA and protein fields. If no transcripts can be obtained, returns an empty array.
     * @param {string} q Variant query (e.g. protein HGVS, cDNA or genomic variant).
     */
    // `isCurrent` says whether the lookup that asked is still the one on the
    // page. The recoder can take a minute, and a lookup no longer waits for it
    // once it has what it needs — so it routinely answers, or fails, after its
    // lookup has finished and the next one has begun. Its failure used to be
    // written onto whatever lookup was running by then: "rs80357906", then
    // "BRCA1 c.5382insC" 40 s later, ended in "Lookup could not complete …
    // upstream outage" for a name that resolves, because the first lookup's
    // recoder had just given up.
    async function getTranscriptsList(q, isCurrent = () => true) {
        try {
            const recResults = await fetchVariantRecoder(q);
            if (!isCurrent()) return [];
            lastRecoderResult = { query: q, data: recResults, error: null };
            const allele = selectRecoderAlleles(recResults, q)[0];
            if (allele) return transcriptsFromRecoderAllele(allele);
        } catch (err) {
            if (!isCurrent()) return [];
            // If the recoder request fails, fall through and return an empty array.
            // Record it though: an empty transcript list because Ensembl is down
            // must not be presented the same way as one because the variant is
            // genuinely unknown.
            lastRecoderResult = { query: q, data: null, error: err };
            LookupProgress.step('recoder', 'fail', describeUpstreamFailure(err));
            if (err && err.retryable) LookupProgress.markUpstreamOutage('recoder');
        }
        return [];
    }
    const form = document.getElementById('variantForm');
    const input = document.getElementById('variantInput');
    const tumorTypeInput = document.getElementById('tumorTypeInput');
    // GRCh38 checkbox: declares genomic-coordinate input GRCh38/hg38.
    // Unchecked (the default) keeps the long-standing GRCh37/hg19 interpretation.
    const grch38Toggle = document.getElementById('grch38Toggle');
    const statusEl = document.getElementById('status');
    const resultSection = document.getElementById('resultSection');
    const geneMap = document.getElementById('geneMap');
    const summaryTable = document.getElementById('summaryTable');
    const rawOutput = document.getElementById('rawOutput');
    // Pre element to display the Ensembl variant_recoder JSON response
    const ensemblOutput = document.getElementById('ensemblOutput');
    // Keep a shareable URL in sync with the current search value so external sites can link
    // directly to this page with a query string like `/?variant=<any-supported-input>`.
    // Parse query params from window.location.search while preserving literal "+" characters.
    // This helps with intronic HGVS such as c.76+1G>A when a referring site provides an
    // unescaped plus sign in the URL.
    const getVariantFromUrl = () => {
        const search = String(window.location.search || '');
        const m = search.match(/[?&]variant=([^&]*)/);
        if (!m) return '';
        try {
            const rawValue = m[1];
            const decodedLiteralPlus = decodeURIComponent(rawValue);
            const decodedFormStyle = decodeURIComponent(rawValue.replace(/\+/g, '%20'));
            // Heuristic:
            // - For generic free-text inputs, treat "+" as space (standard query-string behavior).
            // - Preserve literal "+" for intronic HGVS patterns (e.g. c.76+1G>A) and for
            //   explicitly encoded plus signs (%2B), which decode identically in both modes.
            const looksLikeIntronicHgvs = /(?:^|[\s:])c\.[^\s]*[+-]\d+/i.test(decodedLiteralPlus);
            if (looksLikeIntronicHgvs) return decodedLiteralPlus;
            return decodedFormStyle;
        } catch {
            return m[1];
        }
    };

    const syncVariantInUrl = (variantValue) => {
        try {
            const url = new URL(window.location.href);
            const value = String(variantValue || '').trim();
            if (value) {
                url.searchParams.set('variant', value);
            } else {
                url.searchParams.delete('variant');
            }
            const search = url.searchParams.toString();
            const nextUrl = `${url.pathname}${search ? `?${search}` : ''}${url.hash || ''}`;
            window.history.replaceState({}, '', nextUrl);
        } catch {
            // Ignore URL update errors and continue normal search flow.
        }
    };

    const getTumorTypeFromUrl = () => {
        const search = String(window.location.search || '');
        const m = search.match(/[?&]tumorType=([^&]*)/);
        if (!m) return '';
        try {
            return decodeURIComponent(m[1].replace(/\+/g, '%20'));
        } catch {
            return m[1];
        }
    };

    const syncTumorTypeInUrl = (tumorTypeValue) => {
        try {
            const url = new URL(window.location.href);
            const value = String(tumorTypeValue || '').trim();
            if (value) {
                url.searchParams.set('tumorType', value);
            } else {
                url.searchParams.delete('tumorType');
            }
            const search = url.searchParams.toString();
            const nextUrl = `${url.pathname}${search ? `?${search}` : ''}${url.hash || ''}`;
            window.history.replaceState({}, '', nextUrl);
        } catch {
            // Ignore URL update errors and continue normal search flow.
        }
    };

    // ?assembly=grch38 (hg38/38 also accepted) pre-checks the GRCh38 box, so a
    // shared link reproduces the search on the right build. Absent or anything
    // else means the GRCh37 default.
    const getGrch38FromUrl = () => {
        const search = String(window.location.search || '');
        const m = search.match(/[?&]assembly=([^&]*)/i);
        if (!m) return false;
        try {
            return /^(?:grch38|hg38|38)$/i.test(decodeURIComponent(m[1] || ''));
        } catch {
            return false;
        }
    };

    const syncAssemblyInUrl = (isGrch38) => {
        try {
            const url = new URL(window.location.href);
            if (isGrch38) {
                url.searchParams.set('assembly', 'grch38');
            } else {
                url.searchParams.delete('assembly');
            }
            const search = url.searchParams.toString();
            const nextUrl = `${url.pathname}${search ? `?${search}` : ''}${url.hash || ''}`;
            window.history.replaceState({}, '', nextUrl);
        } catch {
            // Ignore URL update errors and continue normal search flow.
        }
    };

    // Monotonic search counter, shared across submits, for the overlapping-search guard.
    let searchSeq = 0;
    // `rerun` is set when the lookup runs itself again for something it has
    // worked out about the name typed:
    //   { rawInput, tumorType, grch38,   what the first pass read off the form
    //     query, gene,                   what to look up this time
    //     otherName: { name, title, id } the variant ClinVar lists the name under
    //     readOn: { … } }                the transcript the name is now read on
    // The form is NOT read again: by then the user may have typed the next
    // variant into it, and a second pass that picked that up showed one
    // variant's ClinVar record beside another's coordinates.
    const runLookup = async (e, rerun = null) => {
        if (e) e.preventDefault();
        const renamed = rerun && rerun.otherName
            ? { ...rerun.otherName, query: rerun.query, gene: rerun.gene }
            : null;
        // Guard against overlapping searches. Each submit takes the next sequence
        // number; any render/append that runs after a newer submit started is stale and
        // bails via isCurrentSearch(). Without this, a slow earlier search can resolve
        // after a newer one and overwrite the newer results with stale cards.
        const mySeq = ++searchSeq;
        const isCurrentSearch = () => mySeq === searchSeq;
        if (geneMap) {
            for (const plot of geneMap.querySelectorAll('.gene-map-diagram')) geneMapLabelObservers.get(plot)?.disconnect();
            geneMap.replaceChildren();
            geneMap.classList.add('hidden');
        }
        // Reset any previous gene hint.  Without resetting, a prior search that
        // included a gene symbol could incorrectly influence the next query.
        geneHintGlobal = null;
        alterationTypeGlobal = null;
        isGeneOnlyMode = false;
        codonOnlyResolutionGlobal = null;
        // The recoder's last answer is this lookup's own or nobody's. One that
        // came in after the previous lookup had finished stayed here, and the
        // same name looked up again took it for its own being in hand — then
        // waited for the call it had just made: 49 s for the second "KRAS
        // Y64*" on a day Ensembl was not answering, where the first took none.
        // (Found in review.)
        lastRecoderResult = { query: null, data: null, error: null };

        // Normalise user input to improve variant parsing. Accept inputs like
        // "BRAF V600E", "braf:p.v600e", "BRAF:V600E" etc. by converting them
        // to standard HGVS-like strings. This heuristic uppercases gene symbols
        // and prepends "p." to protein variants when missing.
        // `let`, not `const`: when the GRCh38 toggle lifts the coordinates, the
        // raw input is REPLACED by the mapped GRCh37 HGVS — every downstream
        // consumer (buildVariantCoordinateTuple and friends) re-parses rawInput
        // preferentially, and letting them read the original hg38 tokens would
        // pair GRCh38 positions with GRCh37 annotations.
        let rawInput = rerun ? rerun.rawInput : input.value.trim();
        const tumorType = rerun ? rerun.tumorType : (tumorTypeInput ? tumorTypeInput.value.trim() : '');
        const grch38Checked = rerun ? rerun.grch38 : Boolean(grch38Toggle && grch38Toggle.checked);
        // What this lookup was given, for a pass that runs it again.
        const submitted = { rawInput, tumorType, grch38: grch38Checked };
        const rerunWith = fields => ({ ...submitted, otherName: rerun ? rerun.otherName || null : null, readOn: null,
            versionDropped: rerun ? rerun.versionDropped || '' : '', ...fields });
        // Update the URL with the raw submitted value so inbound/outbound links can
        // preserve flexible user-entered formats (HGVS g./c./p., space-separated tokens, etc.).
        if (!rerun) {
            syncVariantInUrl(rawInput);
            syncTumorTypeInUrl(tumorType);
            syncAssemblyInUrl(grch38Checked);
        }
        let query = rawInput;

        // Detect gene-only or gene+descriptor input before normalisation.
        {
            const ALTERATION_DESCRIPTORS = /^(mutation|fusion|rearrangement|loss|amplification|gain|deletion|overexpression|splice|truncation|frameshift|alteration)s?$/i;
            const toks = rawInput.split(/[\s:]+/).filter(Boolean);
            const looksLikeGene = (s) => /^[A-Za-z][A-Za-z0-9-]{1,9}$/.test(s) && !/^(?:chr|NM_|NP_|rs\d)/i.test(s);
            if (toks.length === 1 && looksLikeGene(toks[0])) {
                geneHintGlobal = toks[0].toUpperCase();
                alterationTypeGlobal = null;
                isGeneOnlyMode = true;
            } else if (toks.length === 2 && looksLikeGene(toks[0]) && ALTERATION_DESCRIPTORS.test(toks[1])) {
                geneHintGlobal = toks[0].toUpperCase();
                alterationTypeGlobal = toks[1].toLowerCase().replace(/s$/, '');
                isGeneOnlyMode = true;
            }
        }

        const normalizeVariantInput = (raw) => {
            let s = raw.trim();
            // Mitochondrial HGVS is written "m.": m.8993T>G, alone or after the
            // sequence (NC_012920.1:m.8993T>G — ClinVar's own name — chrM:, MT:)
            // or the gene (MT-ATP6 m.8993T>G). Only the bare form used to be
            // read; the rest became the protein change "p.M.8993T>G".
            {
                const mito = s.match(/^(?:(\S+?)\s*[:\s]\s*)?m\.(\d\S*)$/i);
                if (mito) {
                    const prefix = mito[1] || '';
                    const isSequence = !prefix || isMitochondrialAccession(prefix) || /^(?:chr)?MT?$/i.test(prefix);
                    const isGene = /^(?:MT-)?[A-Z][A-Z0-9]{1,7}$/i.test(prefix);
                    if (isSequence || isGene) {
                        if (!isSequence) geneHintGlobal = prefix.toUpperCase();
                        // Bases in capitals, HGVS keywords in lower case.
                        const change = mito[2].toUpperCase().replace(/DELINS|DEL|INS|DUP|INV/g, k => k.toLowerCase());
                        return `chrMT:g.${change}`;
                    }
                }
            }
            // If the input contains a '>' (looks like genomic substitution), attempt to parse flexible genomic formats.
            if (s.includes('>')) {
                try {
            // Split around '>' to get left (chr/pos/ref) and right (alt)
            const partsGT = s.split('>');
            if (partsGT.length === 2) {
                let left = partsGT[0].trim();
                let right = partsGT[1].trim();
                // Clean alt by removing whitespace and punctuation. Uppercase nucleotides for consistency.
                const alt = right.replace(/\s+/g, '').replace(/[^A-Za-z-]/g, '').toUpperCase();
                // Normalise the left portion by removing commas (thousands separators) and trimming whitespace.
                const leftNorm = left.replace(/,/g, '').trim();
                /*
                 * Attempt to parse the chromosome, position and reference allele from the left side. Support
                 * flexible formats including:
                 *   chr7:g.140453136A
                 *   chr7:140453136A
                 *   7:140453136A
                 *   chr7 g.140453136A
                 *   7 140453136A
                 * The regular expression captures:
                 *   - An optional "chr" prefix
                 *   - The chromosome (digits or X/Y/MT)
                 *   - Optional separator consisting of whitespace or a colon
                 *   - An optional "g" followed by an optional dot
                 *   - The numeric coordinate (group 2)
                 *   - The reference allele (letters or hyphen) (group 3)
                 */
                const m2 = leftNorm.match(/^(?:chr)?([0-9XYMT]+)[\s:]*g?\.?([0-9]+)([A-Za-z-]+)$/i);
                if (m2) {
                    let chrom = m2[1].toUpperCase();
                    const pos = m2[2];
                    const ref = m2[3].toUpperCase();
                    return `chr${chrom}:g.${pos}${ref}>${alt}`;
                }
            }
                } catch {
                    // fall through to other normalizations
                }
            }
            // Handle pasted coordinate rows: "chr7 140453136 A T", "7 140453136 BRAF A T",
            // MAF column order, CSV separators and trailing build columns all land here.
            {
                const row = parseCoordinateRow(s);
                if (row) {
                    if (row.gene && !isChromosomeLikeGeneSymbol(row.gene)) {
                        geneHintGlobal = row.gene;
                    }
                    const hgvs = coordinateRowToGenomicHgvs(row);
                    if (hgvs) return hgvs;
                }
            }
            // If no special cases above matched, continue with other normalisations
            const sOrig = s;
            // If already looks like genomic HGVS (chrX:g.) or contains canonical prefixes, return as-is after trimming.
            // If it looks like a genomic variant (contains ':g.') handle separately: just normalise chr prefix
            if (isGenomicVariant(s)) {
                // Make 'chr' prefix lowercase and leave the rest untouched
                const parts = s.split(':');
                const gene = parts[0];
                const rest = parts.slice(1).join(':');
                // Ensure 'chr' is lowercase and chromosome symbol is unchanged
                return gene.replace(/^chr/i, 'chr') + (rest ? ':' + rest : '');
            }
            // If variant contains a colon with p. or c., still normalise variant part
            if (/:[pc]\./i.test(s)) {
                const [genePart, variantPartRaw] = s.split(/:/);
                let gene = genePart.toUpperCase();
                let variantPart = variantPartRaw.trim();
                // Normalize the variant prefix to lowercase if it's p. or c. (e.g., "P." -> "p." or "C." -> "c.")
                if (/^[pPcC]\./.test(variantPart)) {
                    variantPart = variantPart.charAt(0).toLowerCase() + variantPart.slice(1);
                }
                // One spelling for a substitution: three-letter codes, "Ter" for a stop.
                // ("p.(Arg213Ter)" is the same change, written as a prediction.)
                if (/^p\./i.test(variantPart)) {
                    variantPart = 'p.' + normalizeProteinSubstitution(variantPart.replace(/^p\./i, '').replace(/^\((.+)\)$/, '$1'));
                }
                // For c. variant, just ensure lower-case c and uppercase gene part
                if (/^c\./i.test(variantPart)) {
                    variantPart = 'c.' + variantPart.slice(2);
                }
                return `${gene}:${variantPart}`;
            }
            // A row that looks like coordinates but did not parse must not fall through
            // to the "GENE p.Change" branch below — that is what turned
            // "EIF1AX X 20148674 T TG" into the query "EIF1AX:p.X" and then reported
            // it as a variant that does not exist. Hand the raw text back so the
            // caller can say what is actually wrong with the row.
            if (looksLikeCoordinateRow(s)) {
                return s;
            }
            // Split on whitespace or colon. This catches inputs like "BRAF V600E" or "BRAF:V600E".
            const parts = s.split(/[:\s]+/).filter(Boolean);
            if (parts.length >= 2) {
                let gene = parts[0].toUpperCase();
                let variantPart = parts[1].trim();
                // If the variant part begins with an explicit p. or c. prefix (case-insensitive),
                // normalise the prefix to lowercase and defer any case adjustments until later.
                if (/^[pPcC]\./.test(variantPart)) {
                    variantPart = variantPart.charAt(0).toLowerCase() + variantPart.slice(1);
                } else {
                    // For variants without an explicit prefix, capitalise the first letter
                    // and ensure the trailing amino-acid code (if present) is uppercase.
                    variantPart = variantPart
                        .replace(/^[a-z]/, (m) => m.toUpperCase())
                        .replace(/([0-9])([a-z])$/, (_, num, aa) => num + aa.toUpperCase());
                }
                // Prepend "p." if variant part does not already start with p. or c. or g. (case-insensitive)
                // — unless it starts with a digit. A protein change starts with a
                // residue; "185delAG" and "5382insC" are old nucleotide names, and
                // reading them as "p.185delAG" sent nonsense to every service. They
                // are left as typed and looked up among ClinVar's other names.
                // The same goes for the old way of naming an intronic change by
                // its intron, "IVS8-5T", "IVS4+1G>A": read as a protein change it
                // became residue 8, and a codon nobody asked about was shown.
                if (!/^p\./i.test(variantPart) && !/^c\./i.test(variantPart) && !/^g\./i.test(variantPart)
                    && !/^\d/.test(variantPart) && !/^IVS\d/i.test(variantPart)) {
                    variantPart = 'p.' + variantPart;
                }
                // One spelling for a substitution: three-letter codes, "Ter" for a stop.
                // ("p.(R213X)" is the same change, written as a prediction.)
                if (/^p\./.test(variantPart)) {
                    variantPart = 'p.' + normalizeProteinSubstitution(variantPart.slice(2).replace(/^\((.+)\)$/, '$1'));
                }
                return `${gene}:${variantPart}`;
            }
            return s;
        };
        query = normalizeVariantInput(query);
        // MyVariant and Ensembl call the mitochondrial chromosome MT; hg19 files
        // call it chrM. Asking for "chrM:g.…" was a guaranteed miss at MyVariant,
        // recovered only if Ensembl answered and re-spelled it.
        query = query.replace(/^chrM:g\./i, 'chrMT:g.');
        // "GENE name": what can be looked up among ClinVar's other names if it
        // will not resolve (see resolveClinvarOtherName).
        const typedName = (() => {
            const m = rawInput.match(/^([A-Za-z][A-Za-z0-9-]{1,19})\s*[:\s]\s*(\S+)$/);
            if (!m || isGeneOnlyMode || isGenomicVariant(query) || isChromosomeLikeGeneSymbol(m[1])
                || /^(?:rs\d|N[CGMPRTW]_|X[MPR]_|ENS[GPT]\d|LRG_)/i.test(m[1])) return null;
            return { gene: m[1].toUpperCase(), name: m[2] };
        })();
        // A name that is not HGVS at all: nothing to ask Ensembl or MyVariant.
        // ("GENE:185delAG"; "GENE:IVS8-5T", the old intron notation.)
        const unreadableName = !rerun && /^[A-Za-z][A-Za-z0-9-]*:(?:\d|IVS\d)/i.test(query) && !isGenomicVariant(query);
        if (rerun) {
            // Running again: for the variant ClinVar lists the typed name
            // under, or for the name read on another transcript of the gene.
            query = rerun.query;
            if (rerun.gene) geneHintGlobal = rerun.gene;
        }
        // Log normalized query for debugging
        console.log('[DEBUG] Normalized query:', query);

        LookupProgress.start();
        // A coordinate row that survived normalisation unchanged is one the parser
        // could not read. Say exactly that instead of sending the raw text to the
        // annotation APIs and reporting the miss as "variant not found".
        if (looksLikeCoordinateRow(query)) {
            LookupProgress.step('parse', 'fail', 'unrecognised column layout');
            LookupProgress.finish('fail', 'Could not read that row');
            statusEl.textContent = 'Error: could not read that as a variant row. Expected chromosome, '
                + 'position, then reference and alternate alleles — for example "X 20148674 EIF1AX T TG". '
                + 'HGVS also works: chrX:g.20148675dup or NM_001412.4:c.388dup.';
            resultSection.classList.add('hidden');
            return;
        }
        LookupProgress.step('parse', 'ok', query !== rawInput ? `read as ${query}` : 'HGVS input');
        if (renamed) {
            LookupProgress.step('clinvarName', 'ok',
                otherNameNote(renamed));
        }
        // (Said of the transcript it happened to — a later pass may be reading
        // the name on another one.)
        if (rerun && rerun.versionDropped && query.startsWith(`${rerun.versionDropped.replace(/\.\d+$/, '')}:`)) {
            LookupProgress.note('parse', `${rerun.versionDropped} is a newer version than GRCh37's annotation has `
                + '— read on the version it does have');
        }
        if (rerun && rerun.readOn) {
            const reading = rerun.readOn;
            LookupProgress.note('parse', (reading.rejected || [])
                .map(r => `not a change on ${r.accession} (${r.actual} there, not ${r.stated})`)
                .concat(`on ${reading.accession}, ${reading.basis}`).join(' · '));
        }
        if (query !== rawInput) {
            LookupProgress.resolved({ input: rawInput, genomic: isGenomicVariant(query) ? query : '', gene: geneHintGlobal });
        }

        // ── Gene-only / gene+descriptor mode ────────────────────────────────
        // When the input is just a gene symbol or a gene + alteration descriptor
        // (e.g. "BRAF" or "BRAF amplification"), skip the variant annotation
        // pipeline entirely and render a focused set of gene-level cards instead.
        if (isGeneOnlyMode && geneHintGlobal) {
            const gene = geneHintGlobal;
            const altType = alterationTypeGlobal; // e.g. "amplification" or null

            // Gene-level mode renders its own cards and runs no variant pipeline,
            // so the per-source panel has nothing to report.
            LookupProgress.hide();
            statusEl.textContent = '';
            resultSection.classList.remove('hidden');
            void showGeneMap(geneMap, { gene, assembly: 'GRCh38' }, isCurrentSearch);

            const detailsContainer = document.getElementById('detailsContainer');
            if (detailsContainer) {
                detailsContainer.innerHTML = '';
                detailsContainer.classList.add('hidden');
            }
            summaryTable.innerHTML = '';
            summaryTable.classList.add('hidden');

            const cardsContainer = document.getElementById('cardsContainer');
            if (cardsContainer) cardsContainer.innerHTML = '';
            if (cardsContainer) cardsContainer.classList.remove('hidden');

            // Local aiReviewExtras for gene-only mode (populated by async card callbacks)
            const geneOnlyAiExtras = {};
            // Card results reused by the AI-review buildContext but not spread into
            // supplemental_card_data (they appear top-level in the payload already).
            const geneOnlyCardCache = {};

            // ── Card: CIViC ────────────────────────────────────────────────
            {
                const civicCard = document.createElement('div');
                civicCard.className = 'card';
                const civicTitle = document.createElement('h3');
                civicTitle.textContent = 'CIViC';
                applyCardTheme(civicCard, 'CIViC');
                civicCard.appendChild(civicTitle);
                const content = document.createElement('div');
                content.className = 'card-content';

                // Gene link
                const linksDiv = document.createElement('div');
                linksDiv.style.marginBottom = '0.4rem';
                const encodedGene = encodeURIComponent(gene);
                const geneLinkEl = document.createElement('a');
                geneLinkEl.href = `https://civicdb.org/genes/${gene}/summary`;
                geneLinkEl.target = '_blank';
                geneLinkEl.rel = 'noopener noreferrer';
                geneLinkEl.textContent = `View ${gene} on CIViC`;
                linksDiv.appendChild(geneLinkEl);
                content.appendChild(linksDiv);

                if (altType) {
                    const noteEl = document.createElement('div');
                    noteEl.style.cssText = 'font-size:0.85rem;color:#6b7280;margin-bottom:0.4rem;';
                    noteEl.textContent = `Showing gene-level data for ${gene}. Alteration filter: ${altType}.`;
                    content.appendChild(noteEl);
                }

                // CIViC API section (async)
                const civicApiDiv = document.createElement('div');
                civicApiDiv.style.marginTop = '0.5rem';
                const civicApiSpinner = document.createElement('div');
                civicApiSpinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
                civicApiSpinner.textContent = 'Loading CIViC API data…';
                civicApiDiv.appendChild(civicApiSpinner);
                content.appendChild(civicApiDiv);
                civicCard.appendChild(content);
                if (cardsContainer) cardsContainer.appendChild(civicCard);

                fetchCivicApiData(gene, '').then((civicApiData) => {
                    geneOnlyAiExtras.civic_api = civicApiData;
                    civicApiDiv.innerHTML = '';
                    if (!civicApiData) {
                        civicApiDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">CIViC API not accessible from browser — use the link above to search CIViC directly.</div>';
                        return;
                    }
                    const { gene: apiGene, matchedVariant, assertions } = civicApiData;
                    if (!apiGene) {
                        civicApiDiv.innerHTML = `<div style="font-size:0.82rem;color:#9ca3af;">Gene "${escapeHtml(gene)}" not found in CIViC.</div>`;
                        return;
                    }

                    // Upgrade gene link
                    if (apiGene.id) {
                        geneLinkEl.href = `https://civicdb.org/features/${apiGene.id}/summary`;
                    }

                    const geneLevelHeading = document.createElement('div');
                    geneLevelHeading.style.cssText = 'font-size:0.9rem;font-weight:600;margin:0.45rem 0 0.25rem;';
                    geneLevelHeading.textContent = 'Gene-level data from CIViC:';
                    civicApiDiv.appendChild(geneLevelHeading);

                    // AMP assertion level
                    if (assertions && assertions.length > 0) {
                        const topAssert = assertions[0];
                        const ampLevel = topAssert.ampLevel || topAssert.significance || '';
                        if (ampLevel) {
                            const ampEl = document.createElement('div');
                            ampEl.style.cssText = 'font-size:0.9rem;font-weight:600;margin-bottom:4px;';
                            ampEl.innerHTML = `<strong>AMP/ACMG tier (CIViC):</strong> ${escapeHtml(ampLevel)}`;
                            civicApiDiv.appendChild(ampEl);
                        }
                    }

                    // Gene description
                    if (apiGene.description) {
                        const descDet = document.createElement('details');
                        const descSum = document.createElement('summary');
                        descSum.style.fontSize = '0.85rem';
                        descSum.textContent = 'CIViC gene description';
                        descDet.appendChild(descSum);
                        const descText = document.createElement('div');
                        descText.style.cssText = 'font-size:0.82rem;padding:4px 0;line-height:1.45;color:#374151;';
                        const desc = String(apiGene.description);
                        descText.textContent = desc.length > 600 ? desc.slice(0, 600) + '…' : desc;
                        descDet.appendChild(descText);
                        civicApiDiv.appendChild(descDet);
                    }

                    // Variants list (filter by altType if set, but show all with highlight)
                    const allVariants = Array.isArray(apiGene.variants?.nodes) ? apiGene.variants.nodes : [];
                    if (allVariants.length > 0) {
                        const varDet = document.createElement('details');
                        const varSum = document.createElement('summary');
                        varSum.style.fontSize = '0.85rem';
                        varSum.textContent = `CIViC variants for ${apiGene.name} (${allVariants.length})`;
                        varDet.appendChild(varSum);
                        const varTable = document.createElement('table');
                        varTable.style.cssText = 'width:100%;border-collapse:collapse;font-size:0.79rem;margin-top:4px;';
                        const varThead = varTable.createTHead();
                        const varHrow = varThead.insertRow();
                        ['Variant', 'Types'].forEach((h) => {
                            const th = document.createElement('th');
                            th.textContent = h;
                            th.style.cssText = 'text-align:left;padding:2px 5px;background:#f3f4f6;font-size:0.77rem;';
                            varHrow.appendChild(th);
                        });
                        const varTbody = varTable.createTBody();
                        allVariants.slice(0, 30).forEach((v) => {
                            const tr = varTbody.insertRow();
                            const nameMatch = altType && v.name && v.name.toLowerCase().includes(altType.toLowerCase());
                            if (nameMatch) tr.style.background = '#fffbeb';
                            const vTypes = Array.isArray(v.variantTypes?.nodes)
                                ? v.variantTypes.nodes.map((vt) => vt.name).filter(Boolean).join(', ')
                                : '';
                            [v.name || 'N/A', vTypes || 'N/A'].forEach((val, ci) => {
                                const td = tr.insertCell();
                                if (ci === 0 && v.id) {
                                    const a = document.createElement('a');
                                    a.href = `https://civicdb.org/variants/${v.id}/summary`;
                                    a.target = '_blank';
                                    a.rel = 'noopener noreferrer';
                                    a.textContent = val;
                                    td.appendChild(a);
                                } else {
                                    td.textContent = val;
                                }
                                td.style.cssText = 'padding:2px 5px;border-bottom:1px solid #f0f0f0;vertical-align:top;';
                            });
                        });
                        varDet.appendChild(varTable);
                        if (allVariants.length > 30) {
                            const moreEl = document.createElement('div');
                            moreEl.style.cssText = 'font-size:0.78rem;color:#666;padding:3px 5px;';
                            moreEl.textContent = `Showing 30 of ${allVariants.length} variants. Visit CIViC for the full list.`;
                            varDet.appendChild(moreEl);
                        }
                        civicApiDiv.appendChild(varDet);
                        if (altType) {
                            const filtNote = document.createElement('div');
                            filtNote.style.cssText = 'font-size:0.78rem;color:#b45309;margin-top:3px;';
                            filtNote.textContent = `Rows highlighted in yellow contain "${altType}" in the variant name.`;
                            civicApiDiv.appendChild(filtNote);
                        }
                    }

                    // Assertions table
                    if (assertions && assertions.length > 0) {
                        const assertDet = document.createElement('details');
                        const assertSum = document.createElement('summary');
                        assertSum.style.fontSize = '0.85rem';
                        assertSum.textContent = `CIViC assertions — AMP/ACMG (${assertions.length})`;
                        assertDet.appendChild(assertSum);
                        const aTable = document.createElement('table');
                        aTable.style.cssText = 'width:100%;border-collapse:collapse;font-size:0.79rem;margin-top:4px;';
                        const aThead = aTable.createTHead();
                        const aHrow = aThead.insertRow();
                        ['AMP Level', 'Significance', 'Disease', 'Therapies'].forEach((h) => {
                            const th = document.createElement('th');
                            th.textContent = h;
                            th.style.cssText = 'text-align:left;padding:2px 5px;background:#f3f4f6;font-size:0.77rem;';
                            aHrow.appendChild(th);
                        });
                        const aTbody = aTable.createTBody();
                        assertions.slice(0, 8).forEach((a) => {
                            const tr = aTbody.insertRow();
                            const amp = a.ampLevel || 'N/A';
                            const sig = a.clinicalSignificance || a.significance || 'N/A';
                            const disease = a.disease?.name || 'N/A';
                            const therapies = Array.isArray(a.therapies?.nodes)
                                ? a.therapies.nodes.map((t) => t.name).join(', ')
                                : (Array.isArray(a.therapies) ? a.therapies.join(', ') : 'N/A');
                            [amp, sig, disease, therapies].forEach((val) => {
                                const td = tr.insertCell();
                                td.textContent = val;
                                td.style.cssText = 'padding:2px 5px;border-bottom:1px solid #f0f0f0;vertical-align:top;';
                            });
                        });
                        assertDet.appendChild(aTable);
                        civicApiDiv.appendChild(assertDet);
                    } else {
                        const noAssert = document.createElement('div');
                        noAssert.style.cssText = 'font-size:0.82rem;color:#6b7280;margin-top:2px;';
                        noAssert.textContent = 'No accepted CIViC assertions for this gene.';
                        civicApiDiv.appendChild(noAssert);
                    }

                    const variantCount = allVariants.length;
                    if (variantCount > 0) {
                        const vcEl = document.createElement('div');
                        vcEl.style.cssText = 'font-size:0.8rem;color:#6b7280;margin-top:3px;';
                        vcEl.textContent = `${variantCount} variant${variantCount !== 1 ? 's' : ''} catalogued in CIViC for ${apiGene.name}.`;
                        civicApiDiv.appendChild(vcEl);
                    }
                }).catch(() => {
                    civicApiDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">CIViC API unavailable.</div>';
                });
            }

            // ── Card: OncoKB ───────────────────────────────────────────────
            {
                const oncoCard = document.createElement('div');
                oncoCard.className = 'card';
                const oncoTitle = document.createElement('h3');
                oncoTitle.textContent = 'OncoKB';
                applyCardTheme(oncoCard, 'OncoKB');
                oncoCard.appendChild(oncoTitle);
                const oncoContent = document.createElement('div');
                oncoContent.className = 'card-content';

                const geneLink = document.createElement('a');
                geneLink.href = `https://www.oncokb.org/gene/${encodeURIComponent(gene)}`;
                geneLink.target = '_blank';
                geneLink.rel = 'noopener noreferrer';
                geneLink.textContent = `View ${gene} on OncoKB ↗`;
                oncoContent.appendChild(geneLink);

                if (altType) {
                    const altNote = document.createElement('div');
                    altNote.style.cssText = 'font-size:0.85rem;color:#6b7280;margin-top:0.3rem;';
                    altNote.textContent = `Gene-level view. For specific alteration "${altType}", use the link above to search OncoKB.`;
                    oncoContent.appendChild(altNote);
                }

                oncoCard.appendChild(oncoContent);
                if (cardsContainer) cardsContainer.appendChild(oncoCard);
            }

            // ── Card: PubMed ───────────────────────────────────────────────
            {
                const pmSearchTerm = altType ? `${gene} ${altType}` : gene;
                const pmTumorSearchTerm = tumorType ? `${gene} ${tumorType}` : '';
                const pmVariantTumorSearchTerm = (tumorType && altType) ? `${gene} ${altType} ${tumorType}` : '';
                const pmTabs = [{ label: altType ? 'Gene + Alteration' : 'Gene', term: pmSearchTerm, extraKey: 'pubmed' }];
                if (pmTumorSearchTerm && pmSearchTerm !== pmTumorSearchTerm) {
                    pmTabs.push({ label: 'Gene + Tumor Type', term: pmTumorSearchTerm, extraKey: 'pubmed_tumor_type' });
                    if (pmVariantTumorSearchTerm
                        && pmVariantTumorSearchTerm !== pmSearchTerm
                        && pmVariantTumorSearchTerm !== pmTumorSearchTerm) {
                        pmTabs.push({ label: 'Gene + Alteration + Tumor Type', term: pmVariantTumorSearchTerm, extraKey: 'pubmed_variant_tumor_type' });
                    }
                }
                createPubmedCard({ container: cardsContainer, tabs: pmTabs, extras: geneOnlyAiExtras, isCurrentSearch });
            }

            // ── Card: FDA-Approved Drugs (by gene) ─────────────────────────
            createFdaDrugsCard({ container: cardsContainer, gene, extras: geneOnlyAiExtras, cardCache: geneOnlyCardCache });

            // ── Card: Clinical Trials ──────────────────────────────────────
            createClinicalTrialsCard({ container: cardsContainer, gene, tumorType, cardCache: geneOnlyCardCache });

            // ── Card: Cancer Prevalence (cBioPortal cohort frequency) ──────
            createCbioportalCard({ container: cardsContainer, gene, proteinChange: '', extras: geneOnlyAiExtras });

            // ── Card: Guidelines ───────────────────────────────────────────
            createGuidelinesCard({ container: cardsContainer, tumorType, getGene: () => gene, extras: geneOnlyAiExtras });

            // ── Card: Optional AI Review (gene-only mode) ──────────────────
            createAiReviewCard({
                container: cardsContainer,
                idSuffix: 'Gene',
                introText: 'Send the retrieved gene-level data to OpenRouter for a structured draft interpretation. No request is sent until you click Run AI review.',
                loadingText: 'Gathering gene-level context for AI review…',
                isCurrentSearch,
                buildContext: async (userNotes) => {
                    // Supplemental context for gene-only mode: skip coordinate-dependent
                    // calls, and reuse what the cards already fetched — a fresh fetch is
                    // the fallback, not the default.
                    const fdaPromise = Array.isArray(geneOnlyCardCache.fda_companion_diagnostics_records)
                        ? Promise.resolve(geneOnlyCardCache.fda_companion_diagnostics_records)
                        : fetchFdaCompanionDiagnostics(gene).catch(() => []);
                    const bbkbPromise = (geneOnlyAiExtras.bbkb_biomarker_therapies && Array.isArray(geneOnlyAiExtras.bbkb_biomarker_therapies.results))
                        ? Promise.resolve(geneOnlyAiExtras.bbkb_biomarker_therapies)
                        : fetchBbkbBiomarkerTherapies(gene).catch(() => ({ total_matched: 0, returned: 0, results: [] }));
                    const trialsPromise = (geneOnlyCardCache.clinical_trials && Array.isArray(geneOnlyCardCache.clinical_trials.studies))
                        ? Promise.resolve(geneOnlyCardCache.clinical_trials)
                        : fetchClinicalTrials(gene, tumorType).catch(() => ({ total: 0, studies: [] }));
                    const [fdaRecords, bbkbTherapies, clinicalTrialData] = await Promise.all([
                        fdaPromise,
                        bbkbPromise,
                        trialsPromise
                    ]);
                    const pubmedTerm = altType ? `${gene} ${altType}` : gene;
                    // Prefer the PubMed card's already-fetched data over re-fetching.
                    // Re-fetching alongside the card increases NCBI concurrency and can
                    // drop abstracts when efetch hits the rate limit.
                    const cachedPubmed = geneOnlyAiExtras.pubmed;
                    const pubmedPromise = (cachedPubmed && Array.isArray(cachedPubmed.articles) && cachedPubmed.articles.length > 0)
                        ? Promise.resolve({ total: cachedPubmed.total ?? cachedPubmed.articles.length, articles: cachedPubmed.articles })
                        : fetchPubmedArticles(pubmedTerm, 5).catch(() => ({ total: 0, articles: [] }));
                    const civicPromise = geneOnlyAiExtras.civic_api
                        ? Promise.resolve(geneOnlyAiExtras.civic_api)
                        : fetchCivicApiData(gene, '').catch(() => null);
                    const openFdaPromise = (geneOnlyAiExtras.openfda && Array.isArray(geneOnlyAiExtras.openfda.results))
                        ? Promise.resolve(geneOnlyAiExtras.openfda)
                        : fetchOpenFdaDrugLabels(gene).catch(() => null);
                    const [pubmedData, civicData, openFdaData] = await Promise.all([
                        pubmedPromise,
                        civicPromise,
                        openFdaPromise
                    ]);
                    const supplementalContext = {
                        ...geneOnlyAiExtras,
                        civic_api: civicData,
                        pubmed: pubmedData,
                        openfda_drug_labels: condenseOpenFdaForAi(openFdaData)
                    };
                    // The card's copy under `openfda` would duplicate `openfda_drug_labels`
                    // in the payload — for drug-rich genes that is the dominant context,
                    // doubled. Keep the one canonical key.
                    if (supplementalContext.openfda_drug_labels && supplementalContext.openfda) {
                        delete supplementalContext.openfda;
                    } else if (supplementalContext.openfda) {
                        supplementalContext.openfda = condenseOpenFdaForAi(supplementalContext.openfda);
                    }
                    return {
                        submitted_query: rawInput,
                        gene,
                        alteration_type: altType,
                        tumor_type: tumorType,
                        user_notes: userNotes || undefined,
                        fda_companion_diagnostics_records: fdaRecords,
                        bbkb_biomarker_therapies: bbkbTherapies,
                        clinical_trials: clinicalTrialData,
                        supplemental_card_data: supplementalContext
                    };
                }
            });

            return; // Skip the variant annotation pipeline
        }
        // ── End gene-only mode ───────────────────────────────────────────────

        // ── Assembly handling for genomic-coordinate input ───────────────────
        // Everything downstream — MyVariant hg19, the GRCh37 recoder mirror, the
        // ClinVar region pulls — speaks GRCh37, so a GRCh38 coordinate is lifted
        // ONCE, up front and strictly. Two ways in: the checkbox declares bare
        // coordinates (chr7:g.…, pasted rows) GRCh38; an NC_ accession declares
        // its own assembly through its version and wins over the checkbox in
        // BOTH directions (the accession is unambiguous, the checkbox can be
        // stale). Transcript-level input (c./p.) has no assembly and is
        // untouched. A failed mapping is an error, never a silent fall-through:
        // hg38 coordinates labelled hg19 would annotate the wrong locus.
        inputLiftoverGlobal = null;
        if (isGenomicVariant(query)) {
            const ncAssembly = assemblyFromNcAccession(query);
            const chrForm = ncGenomicToChr(query);
            if (chrForm) {
                query = chrForm;
                rawInput = query;
            }
            const assembly = ncAssembly || (grch38Checked ? 'GRCh38' : 'GRCh37');
            if (ncAssembly === 'GRCh37' && grch38Checked) {
                LookupProgress.step('liftover', 'warn', 'accession version says GRCh37 — checkbox ignored');
            }
            if (assembly === 'GRCh38' && !splitGenomicHgvsPositions(query)) {
                // NC_012920 (mitochondrial — identical in both builds), LRG_ and
                // scaffold accessions carry no chromosomal coordinate to remap;
                // the recoder resolves them on their own terms. Note it and move on.
                LookupProgress.step('liftover', 'warn', 'no chromosomal coordinate to remap — input left as-is');
            } else if (assembly === 'GRCh38' && isMitochondrialChromosome(query.split(':')[0])) {
                // The mitochondrial genome is one sequence in both assemblies, so
                // there is nothing to convert. Every spelling of a mitochondrial
                // variant is read as "chrMT:g.…" by now, which sent it to
                // Ensembl's assembly map all the same — a round trip for the
                // answer "8993", and a failed lookup whenever that service was down.
                LookupProgress.step('liftover', 'empty', 'not needed — the mitochondrial sequence is the same in both assemblies');
            } else if (assembly === 'GRCh38') {
                const grch38Query = query;
                LookupProgress.step('liftover', 'running');
                try {
                    query = await mapGrch38GenomicToGrch37(grch38Query);
                    if (!isCurrentSearch()) return;
                    const pre = splitGenomicHgvsPositions(grch38Query);
                    const post = splitGenomicHgvsPositions(query);
                    if (pre && post) inputLiftoverGlobal = { pos37: post.start, pos38: pre.start };
                    rawInput = query;
                    LookupProgress.step('liftover', 'ok', `${grch38Query} (GRCh38) → ${query}`);
                    LookupProgress.resolved({ input: `${grch38Query} (GRCh38)`, genomic: query, gene: geneHintGlobal });
                } catch (liftErr) {
                    if (!isCurrentSearch()) return;
                    LookupProgress.step('liftover', 'fail', liftErr.message);
                    LookupProgress.finish('fail', 'GRCh38 → GRCh37 mapping failed');
                    statusEl.textContent = `Error: could not map ${grch38Query} (GRCh38) to GRCh37 — ${liftErr.message}. `
                        + 'The annotation sources are GRCh37/hg19-based, so the lookup cannot proceed without this conversion.';
                    resultSection.classList.add('hidden');
                    return;
                }
            }
        }

        // Parse a triple‑coded protein change from the input query (e.g. p.Val600Glu or VAL600GLU).
        targetProtGlobal = null;
        {
            // Look for p. notation with three‑letter amino acid codes
            // The new residue has to end the change: p.Gln1756ProfsTer74 is a
            // frameshift, not the substitution Gln1756Pro.
            const mTriple = query.match(/p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})(?![A-Za-z])/);
            if (mTriple) {
                // Combine uppercase triple letters and position
                targetProtGlobal = (mTriple[1] + mTriple[2] + mTriple[3]).toUpperCase();
            }
        }
        // Parse a cDNA change from the input query (e.g. c.178_186del) to prioritise variant candidates.
        targetCdnaGlobal = null;
        {
            const cdMatch = query.match(/c\.[^\s]+/i);
            if (cdMatch) {
                targetCdnaGlobal = cdMatch[0].trim().toLowerCase();
            }
        }
        // Fetch transcript list via variant_recoder in parallel to other operations.  Always
        // attempt this call regardless of whether the input is genomic, cDNA or protein.
        // The variant_recoder can still return useful transcript annotations for complex
        // genomic variants that MyVariant.info does not index (e.g. delins).  If this
        // request fails, transcriptsFromRecoder will remain an empty array.
        // Start the recoder WITHOUT awaiting it. The whole pipeline used to block
        // on this call before even trying the direct MyVariant search — during an
        // Ensembl outage that meant ~37s of retries/timeouts in front of a result
        // that the direct search then produced in ~2s. The promise is awaited only
        // where its answer is actually needed: in full before the recoder-candidate
        // fallback, and with a short grace period before rendering a result that
        // was resolved without it (so a healthy Ensembl still contributes RefSeq
        // transcript nomenclature, but a sick one cannot hold the page hostage).
        transcriptsFromRecoder = [];
        // A coding change named on a gene symbol does not say which transcript it
        // is counted on. Ensembl, asked "PTEN:c.512T>G", picks one itself and
        // warns that it did, and it does not answer "BRCA1:c.5266dup" within a
        // minute. So for those the recoder is not asked here: the lookup first
        // settles which transcript the name is read on (below), and asks about
        // that — or not at all, when MyVariant already holds the variant.
        const geneSymbolName = geneSymbolCodingName(query);
        if (geneSymbolName) {
            fetchManeSelectAccessions(geneSymbolName.gene);
            fetchClinicalTranscripts(geneSymbolName.gene);
        }
        else if (geneHintGlobal) maneSelectForLabel(geneHintGlobal);
        const askRecoder = (asked) => {
            LookupProgress.step('recoder', 'running');
            return recoderTranscripts(asked);
        };
        // Set once this lookup's transcript rows have been decided — the
        // recoder's, VEP's, or the record's own. The lookup stops waiting for the
        // recoder as soon as VEP has answered, and the recoder typically answers
        // a second or two after that: in the middle of what remains. Its rows
        // carry no protein change, and its late arrival used to replace VEP's —
        // F508del by its g. name came out "c.1521_1523del · p.: N/A · Effect:
        // N/A" whenever Ensembl took 3 s over it rather than 1 — while a late
        // failure emptied the rows altogether. After this point the recoder's
        // outcome is only reported.
        let transcriptRowsSettled = false;
        // Set when the recoder's answer is no longer wanted at all: ClinVar has
        // said which variants a protein-level name could be (see namesAhead), or
        // MyVariant which single-base changes give a substitution — and why,
        // for the panel.
        let recoderSetAside = false;
        let recoderSetAsideWhy = 'ClinVar had said which variants the name could be';
        // The alleles MyVariant lists for a protein substitution, in the shape
        // of a recoder answer (see proteinSubstitutionAlleles); and whether it
        // has shown that no single-base change gives it.
        let allelesFromRecords = null;
        let noSingleBaseChange = false;
        // ...and where that residue's codon lies, as its records have it: what
        // the codon is found by when Ensembl does not answer for that either.
        let residueCodon = null;
        // An rsID or a name comes back from the recoder as several alleles, and
        // the rows getTranscriptsList returns are the FIRST one's. That is put
        // right once, further down, for the allele the lookup settled on — but
        // the recoder may answer after that point (it is no longer waited for),
        // and then its first allele's rows stood: rs113488022 showed
        // chr7:g.140453136A>T and ClinVar 13961 beside "c.1799T>C", V600A's, and
        // asked PubMed about that. Set as soon as the allele is known; from
        // then on rows are taken for that allele whenever they arrive.
        let rowsForChosenAllele = null;
        const recoderTranscripts = (asked) => getTranscriptsList(asked, isCurrentSearch).then((list) => {
            // Guard the shared state: a stale search's late-resolving recoder must
            // not overwrite the transcripts or progress panel of a newer search.
            if (!isCurrentSearch()) return list;
            if (transcriptRowsSettled || recoderSetAside) {
                // Not a warning: this is how most lookups end now, and nothing
                // was lost. The grey "contributed nothing" state says that.
                LookupProgress.stepUnlessFailed('recoder', 'empty', recoderSetAside
                    ? `answered after ${recoderSetAsideWhy} — not needed`
                    : 'answered after the result was ready — not needed: the variant was resolved without it');
                return list;
            }
            if (rowsForChosenAllele) list = rowsForChosenAllele(list, asked);
            transcriptsFromRecoder = list;
            // A Variation Services fallback answer carries genomic candidates but
            // no transcript nomenclature — say that, not "no transcript match".
            const viaVs = lastRecoderResult.query === query
                && lastRecoderResult.data && lastRecoderResult.data.__vsFallback;
            LookupProgress.stepUnlessFailed('recoder',
                list.length ? 'ok' : (viaVs ? 'warn' : 'empty'),
                list.length
                    ? `${list.length} transcript${list.length === 1 ? '' : 's'}`
                    : (viaVs
                        ? 'variant placed by NCBI Variation Services — Ensembl had not answered'
                        : 'no transcript match'));
            return list;
        }).catch((recoderErr) => {
            // getTranscriptsList swallows its own errors, so this is a safety net.
            if (!isCurrentSearch()) return [];
            if (!transcriptRowsSettled) transcriptsFromRecoder = [];
            LookupProgress.step('recoder', 'fail', describeUpstreamFailure(recoderErr));
            if (recoderErr && recoderErr.retryable) LookupProgress.markUpstreamOutage('recoder');
            return [];
        });
        const recoderAskedAt = Date.now();
        let transcriptsPromise = geneSymbolName || unreadableName ? Promise.resolve([]) : askRecoder(query);
        // Set once ClinVar's other names have been consulted for this lookup.
        let otherNameAsked = false;
        // ...and, where they were asked while Ensembl was still working, the
        // answer on its way, until some step has looked at it.
        let namesAhead = null;
        // The variants ClinVar has for the typed name, where they are several
        // and it does not say which: { how: 'several' | 'described', variants }.
        let nameShared = null;
        const consultOtherNames = async () => {
            otherNameAsked = true;
            LookupProgress.step('clinvarName', 'running');
            const told = {};
            const known = await resolveClinvarOtherName(typedName.gene, typedName.name, undefined, told);
            return { known, told };
        };
        // The lookup run again, for the variant ClinVar knows the name by.
        const forOtherName = known => rerunWith({ query: known.hgvs, gene: typedName.gene,
            otherName: { name: typedName.name, title: known.title, id: known.id, basis: known.basis } });
        const otherNamesSettledNothing = (known, told) => {
            LookupProgress.step('clinvarName', known === null ? 'empty' : 'warn',
                otherNameOutcomeText(told, typedName.gene, typedName.name));
            if ((told.outcome === 'described' || told.outcome === 'several') && told.candidates.length > 1) {
                nameShared = { how: told.outcome, variants: told.candidates };
            }
        };
        if (!query) return;
        statusEl.textContent = 'Processing...';
        resultSection.classList.add('hidden');
        try {
            if (unreadableName) {
                LookupProgress.step('parse', 'fail', 'not HGVS');
                throw Object.assign(new Error(`"${rawInput}" is not a name this tool can read. A variant is written in HGVS — `
                    + `${typedName ? typedName.gene : 'GENE'} c.…, NM_…:c.…, chr7:g.… — or as a coordinate row.`), { unreadableName: true });
            }
            let gVariant = query;
            rowsForChosenAllele = (list, asked) => {
                // Only where the answer can hold several alleles and one has
                // been settled on; a genomic query's answer is its own allele.
                if (isGenomicVariant(asked) || !isGenomicVariant(gVariant)) return list;
                const answer = lastRecoderResult.query === asked ? lastRecoderResult.data : null;
                return answer ? recoderTranscriptsForGenomic(answer, gVariant, asked) : list;
            };
            let recoderData = null;
            let annotation = null;
            // Global candidate variant list. When the Ensembl variant recoder produces multiple genomic
            // representations (e.g. hgvsg or spdi), they will be converted to hg19 and stored here. This
            // array is defined outside of the recoder loop so that it can be referenced later, e.g. when
            // free‑text MyVariant searches fail and we want to try alternate g. notations such as delins.
            let candidateVariants = [];
            // Which of the recoder's alleles each candidate spelling belongs to,
            // and — where a protein-level name has records for several alleles —
            // the ones not shown: { others: [id], tied }.
            const candidateAlleleIndex = new Map();
            let allelesOnRecord = null;
            // A gene given beside coordinates that is not the allele's:
            // { given, gene, alias } (see geneGivenBesideCoordinates).
            let geneGivenElsewhere = null;
            const vepByVariant = new Map();
            const vepStartedAt = new Map();
            const fetchLookupVep = (variant, { leftAlignedToo = true } = {}) => {
                if (!vepByVariant.has(variant)) {
                    vepStartedAt.set(variant, Date.now());
                    vepByVariant.set(variant, fetchVepHgvsHg19(variant));
                    // An in-frame indel is put to VEP a second time, left-aligned,
                    // for the protein names on reverse-strand transcripts (see
                    // reverseStrandRowsFrom). Which strand its transcripts are on
                    // only VEP's answer says, so the second question goes out
                    // alongside the first, wherever that is asked, rather than
                    // after it: the result does not wait a round trip longer.
                    if (leftAlignedToo && inFrameIndel(variant)) {
                        lookupVepSpelling(variant).then((spelling) => {
                            if (spelling.checked && spelling.askedBy !== variant && isCurrentSearch()) {
                                fetchLookupVep(spelling.askedBy, { leftAlignedToo: false }).catch(() => {});
                            }
                        });
                    }
                }
                return vepByVariant.get(variant);
            };
            // The reference around an indel is read once per lookup: for the
            // allele's other MyVariant records, for a row's alleles, and for
            // the spelling VEP is asked by on reverse-strand transcripts
            // (vepSpellingFor).
            const referenceByWindow = new Map();
            const lookupReference = (chrom, start, end) => {
                const key = `${chrom}:${start}-${end}`;
                if (!referenceByWindow.has(key)) referenceByWindow.set(key, fetchIdentityReference(chrom, start, end));
                return referenceByWindow.get(key);
            };
            // (With a deadline of its own: the reference request is timed, but
            // an answer that stalls once it has begun is not, and the result
            // would wait on it for ever. Found in review.)
            const vepSpellingByAllele = new Map();
            const lookupVepSpelling = (allele) => {
                if (!vepSpellingByAllele.has(allele)) {
                    vepSpellingByAllele.set(allele, settledWithin(vepSpellingFor(allele, lookupReference),
                        API_TIMEOUT_MS.identityReference + 1000, 'reference not read in time').catch(() => uncheckedVepSpelling(allele)));
                }
                return vepSpellingByAllele.get(allele);
            };
            // Allele-level identity check against the reference (see
            // compareGenomicAlleles). Memoised the same way as VEP so it can be
            // started the moment the recoder re-spells a genomic input and simply
            // collected once the rest of the lookup has settled, instead of adding
            // a round trip at the end. It never rejects, so an early start that is
            // never collected cannot surface as an unhandled rejection.
            // The input's own reference bases (a row's REF column, bases spelled
            // out in HGVS) against GRCh37 — started now, collected before anything
            // is rendered. See statedReferenceBases.
            const statedReference = isGenomicVariant(query) ? statedReferenceBases(rawInput, query) : null;
            let statedReferenceVerdict = null;
            const statedReferenceCheck = statedReference
                ? verifyStatedReference(statedReference).then((verdict) => (statedReferenceVerdict = verdict))
                : null;
            // The verdict usually lands within half a second, long before the rest
            // of the lookup. It is looked at wherever the lookup pauses anyway, so
            // a wrong-build input is told so at once rather than after everything
            // else has been fetched for it.
            const refuseStatedReferenceMismatch = () => {
                if (!statedReferenceVerdict || statedReferenceVerdict.status !== 'mismatch' || !isCurrentSearch()) return;
                const clip = bases => (bases.length > 24 ? `${bases.slice(0, 24)}…` : bases);
                const end = statedReference.start + statedReference.bases.length - 1;
                const where = `${statedReference.chrom}:${statedReference.start}${end > statedReference.start ? `-${end}` : ''}`;
                LookupProgress.step('identity', 'fail',
                    `input gives ${clip(statedReference.bases)} at ${where}; GRCh37 has ${clip(statedReferenceVerdict.actual)}`);
                throw new Error(
                    `Reference mismatch: the input gives ${clip(statedReference.bases)} at ${where}, but GRCh37/hg19 has `
                    + `${clip(statedReferenceVerdict.actual)} there. `
                    + (inputLiftoverGlobal
                        ? 'Check the position and the reference allele.'
                        : 'If these coordinates are GRCh38/hg38, tick the GRCh38 box and look it up again; '
                            + 'otherwise check the position and the reference allele.'));
            };
            const alleleCheckByVariant = new Map();
            const checkResolvedAllele = resolved => {
                if (!alleleCheckByVariant.has(resolved)) {
                    alleleCheckByVariant.set(resolved, compareGenomicAlleles(query, resolved));
                }
                return alleleCheckByVariant.get(resolved);
            };
            // MyVariant's id for a ClinVar insertion or duplication is frequently
            // not the allele ClinVar describes (see reconcileClinvarAllele). Every
            // record passes through one of these two before it is used.
            //
            // By genomic id — the lookup already knows which allele it wants, so a
            // ClinVar block belonging to another one is removed. A record that held
            // nothing else is "no record", reported the way a 404 is.
            const fetchRecordForAllele = async (id) => {
                const reconciled = await reconcileClinvarAllele(await fetchMyVariant(id), false);
                if (reconciled.status === 'clinvar-dropped') {
                    console.log('[DEBUG] MyVariant files ClinVar allele', reconciled.clinvarAllele, 'under', id, '— ClinVar block not used');
                }
                if (!reconciled.record) {
                    const err = new Error(`MyVariant.info holds no record for ${id} itself`);
                    err.status = 404;
                    err.notFound = true;
                    throw err;
                }
                return reconciled.record;
            };
            // By name (c., p., rsID) — if ClinVar's name is what matched, ClinVar's
            // HGVS says which allele that is. Returns null when the hit turns out
            // to hold nothing for the allele the name matched.
            let clinvarRekeyed = false;
            // The alleles MyVariant files under the rsID that was looked up, the
            // one shown first.
            let rsidAlleles = [];
            // A gene-symbol coding name whose transcript could not be settled.
            let transcriptUnsettled = false;
            // A protein-level name and what it came to (see proteinNameReading).
            // `typedX`: the new residue was written "X" and read as a stop.
            // (Only for a name on a gene symbol: the codon is found through the gene.)
            const typedX = !rerun && Boolean(typedName) && typedResidueX(rawInput, query);
            let proteinNameOpen = null;
            // A protein change named on a protein accession: the codon is then
            // found on that protein (see translationForProteinName), once
            // Ensembl's answer has said which of its own it is.
            const proteinAccession = (query.match(/^((?:[NXY]P_|ENSP)\d+(?:\.\d+)?):p\./i) || [])[1] || '';
            let accessionTranslation = '';
            // How a gene-symbol coding name was read ({ typed, accession, basis }),
            // and everything MyVariant returned for the name as typed.
            let nameReadOn = rerun && rerun.readOn ? { ...rerun.readOn } : null;
            let nameSearchHits = [];
            let nameSearchFailed = false;
            // A gene-symbol name that ClinVar's own name for a variant settled:
            // { typed, gene, change, accession } — the transcript of that name.
            let nameSettledByClinvar = null;
            const adoptNamedHit = async (hit) => {
                const record = await fetchMyVariant(hit._id);
                const reconciled = await reconcileClinvarAllele(record, recordFoundThroughClinvar(record, query));
                if (!reconciled.record) return null;
                clinvarRekeyed = reconciled.status === 'rekeyed';
                if (reconciled.status === 'rekeyed') {
                    LookupProgress.step('myvariant', 'ok',
                        `ClinVar record found — allele ${reconciled.clinvarAllele} from ClinVar's own HGVS (MyVariant files it under ${hit._id})`);
                } else if (reconciled.status === 'clinvar-dropped') {
                    LookupProgress.step('myvariant', 'ok',
                        `record found — its ClinVar entry describes ${reconciled.clinvarAllele}, a different allele, and is not used`);
                } else if (reconciled.status === 'unverified') {
                    LookupProgress.step('myvariant', 'warn',
                        `record found — its id could not be checked against ClinVar's ${reconciled.clinvarAllele}`);
                }
                return { gVariant: reconciled.record._id, annotation: reconciled.record };
            };

            // If query is already in genomic HGVS format (chrN:g.posRef>Alt), try fetching directly.
            if (isGenomicVariant(query)) {
                console.log('[DEBUG] Detected genomic HGVS input, attempting direct fetch:', query);
                LookupProgress.step('myvariant', 'running');
                try {
                    annotation = await fetchRecordForAllele(query);
                    gVariant = query;
                    LookupProgress.step('myvariant', 'ok', 'annotation found');
                    console.log('[DEBUG] Direct genomic fetch succeeded for', query);
                } catch (errDirectGenomic) {
                    // 404 is the routine answer for an indel MyVariant does not index.
                    LookupProgress.step('myvariant',
                        errDirectGenomic && errDirectGenomic.notFound ? 'empty' : 'fail',
                        errDirectGenomic && errDirectGenomic.notFound
                            ? 'no record for this variant'
                            : describeUpstreamFailure(errDirectGenomic));
                    if (errDirectGenomic && errDirectGenomic.retryable && !errDirectGenomic.notFound) {
                        LookupProgress.markUpstreamOutage('myvariant');
                    }
                    // A miss does not change the declared input assembly or allele.
                    // Explicit GRCh38 input was already converted above.
                }
                refuseStatedReferenceMismatch();
            }

            // If this appears to be a protein variant (e.g. contains p.) and not already genomic
            // or rsID, attempt a direct MyVariant search first. This often resolves to the
            // correct genomic variant more reliably than using variant_recoder.
            const isProteinVariant = /p\./i.test(query);
            const looksLikeNonGenomic = !isGenomicVariant(query) && !/^rs\d+/i.test(query);
            // We previously attempted a direct MyVariant search for protein variants here, but this rarely
            // returned useful results. The search has been removed in favour of always going through the
            // Ensembl Variant Recoder for non-genomic variants.

            // Attempt a direct MyVariant search for protein or cDNA queries before using
            // the Ensembl Variant Recoder. This improves support for well‑known variants
            // such as BRAF V600E and EGFR L858R. Try the original query and a version
            // with colons replaced by spaces. Only perform this search when the input
            // is non‑genomic and no annotation has been found yet.
            if (!annotation && looksLikeNonGenomic && (isProteinVariant || /c\./i.test(query))) {
                try {
                    // Try direct search using the query as provided (e.g. "BRAF:p.Val600Glu").
                    // MyVariant not answering must not skip what follows: a name
                    // on a gene symbol still has to be read on one of the gene's
                    // own transcripts, not handed to Ensembl as typed — which is
                    // what a failed search used to lead to, without a word.
                    let named = [];
                    try {
                        named = await searchMyVariant(query);
                        if (!named.length && query.includes(':')) {
                            // Replace colons with spaces for free‑text lookup (e.g. "BRAF p.Val600Glu").
                            named = await searchMyVariant(query.replace(/:/g, ' '));
                        }
                    } catch (searchErr) {
                        console.log('[DEBUG] Direct MyVariant search error:', searchErr);
                        named = [];
                        // Not the same as "no record carries the name": the card
                        // says so where a record could have decided the reading.
                        nameSearchFailed = true;
                        LookupProgress.step('myvariant', 'warn',
                            `name search failed (${describeUpstreamFailure(searchErr)}) — records under this name could not be checked`);
                    }
                    if (!isCurrentSearch()) return;
                    nameSearchHits = named.raw || [];
                    let hit = named[0] || null;
                    /*
                     * "GENE c.X" does not say which transcript c.X is counted on.
                     * When ClinVar itself names a hit that way the matter is settled
                     * (variantNameRank). Otherwise MyVariant's hits are c.X on SOME
                     * transcript, and with no hit at all Ensembl would be left to
                     * choose one. So ask which transcripts the gene is reported on
                     * — MANE Select, and MANE Plus Clinical where there is one —
                     * and read the name on the first of those a record carries it
                     * on (chooseNameReading). From here on the lookup is for
                     * "NM_…:c.X", which every later step treats exactly.
                     * If that cannot be learned in time, the old ranking stands.
                     */
                    if (geneSymbolName && hit && variantNameRank(hit, query)[0] === 1) {
                        // Settled by ClinVar's own name for the variant. Which
                        // transcript that name is on is kept for the card: where
                        // it is not MANE Select, the card says so.
                        nameSettledByClinvar = {
                            typed: `${geneSymbolName.gene} ${geneSymbolName.change}`,
                            gene: geneSymbolName.gene,
                            change: geneSymbolName.change,
                            accession: clinvarNamedTranscript(hit, geneSymbolName.change),
                            hitId: hit._id
                        };
                    } else if (geneSymbolName) {
                        const standard = await standardTranscriptForGene(geneSymbolName.gene);
                        if (!isCurrentSearch()) return;
                        if (standard) {
                            // A MyVariant hit counts only if it is this change on the
                            // transcript chosen — in any version: snpEff's rows lag ClinVar's.
                            const reading = chooseNameReading(named, geneSymbolName.gene, geneSymbolName.change, standard);
                            hit = reading.hit;
                            nameReadOn = {
                                typed: `${geneSymbolName.gene} ${geneSymbolName.change}`,
                                gene: geneSymbolName.gene,
                                change: geneSymbolName.change,
                                accession: reading.accession,
                                basis: reading.basis,
                                select: standard.accession,
                                // ('' where it is ClinVar's naming transcript standing in.)
                                selectLabel: (standard.basis.match(/MANE Select|RefSeq Select/) || [''])[0],
                                hitId: reading.hit ? reading.hit._id : '',
                                alternatives: reading.alternatives,
                                untried: reading.untried,
                                rejected: [],
                                searchFailed: nameSearchFailed && !reading.hit
                            };
                            // (gVariant still holds the name as typed until something resolves.)
                            if (gVariant === query) gVariant = `${reading.accession}:${geneSymbolName.change}`;
                            query = `${reading.accession}:${geneSymbolName.change}`;
                            if (!geneHintGlobal) geneHintGlobal = geneSymbolName.gene;
                            LookupProgress.note('parse', `on ${reading.accession}, ${reading.basis}`);
                        } else {
                            // Said, not hidden: what follows is the old behaviour.
                            transcriptUnsettled = true;
                            LookupProgress.step('parse', 'warn', `read as ${query} — could not learn which transcript is `
                                + `${geneSymbolName.gene}'s standard one, so the name is read on whichever matches first`);
                        }
                    }
                    if (hit && hit._id) {
                        console.log('[DEBUG] Direct MyVariant search hit', hit._id);
                        const adopted = await adoptNamedHit(hit);
                        if (adopted) {
                            gVariant = adopted.gVariant;
                            annotation = adopted.annotation;
                        }
                    }
                } catch (directErr) {
                    console.log('[DEBUG] Direct MyVariant search error:', directErr);
                }
                // Now it is known what to ask the recoder — and whether to: a
                // variant MyVariant holds gets its transcripts from VEP.
                if (geneSymbolName && !annotation) transcriptsPromise = askRecoder(query);
            }

            // An rsID is looked up in MyVariant first. It says at once which alleles
            // it files under the rsID; Ensembl's recoder, which used to be waited
            // for, takes about 45 s over rs80357906 — four 12 s attempts here, each
            // abandoned — after which the lookup fell back to this very search,
            // 49 s late. The recoder keeps running and VEP supplies the
            // transcripts. See rankRsidAlleles for a site with several alleles.
            if (!annotation && /^rs\d+$/i.test(query)) {
                try {
                    const alleles = rankRsidAlleles(await searchMyVariant(query));
                    if (!isCurrentSearch()) return;
                    if (alleles.length) {
                        LookupProgress.step('myvariant', 'ok', alleles.length === 1
                            ? `${query} is one allele here: ${alleles[0]._id}`
                            : `${query} names ${alleles.length} alleles here — showing the best documented, ${alleles[0]._id}`);
                        const adopted = await adoptNamedHit(alleles[0]);
                        if (!isCurrentSearch()) return;
                        if (adopted) {
                            gVariant = adopted.gVariant;
                            annotation = adopted.annotation;
                            rsidAlleles = alleles.map(hit => hit._id);
                        }
                    }
                } catch (rsErr) {
                    console.log('[DEBUG] MyVariant rsID search error:', rsErr);
                }
            }

            /*
             * If we still don't have an annotation, fall back to using the Ensembl variant_recoder
             * to resolve to a genomic variant and/or retrieve transcript‑level annotations.
             * Even for genomic HGVS inputs we attempt the recoder because complex delins variants
             * may not be indexed by MyVariant.info and the recoder can still provide useful
             * transcript information. When an annotation is eventually found this block is
             * skipped.
             */
            if (!annotation) {
                if (!isGenomicVariant(query)) {
                    statusEl.textContent = 'Converting variant...';
                } else {
                    statusEl.textContent = 'Recoder fallback…';
                }
                /*
                 * A protein-level name that is not a substitution — a deletion,
                 * a duplication, a frameshift — is the kind Ensembl takes
                 * longest over (a minute, when it does not answer at all), and
                 * the kind where what it gives is only ITS allele for the
                 * protein change. ClinVar's names are asked meanwhile:
                 *   - one variant is known by the name: that settles it, and
                 *     the wait is over ("CFTR F508del" took 32 s on a slow day
                 *     for Ensembl, 30 of them waiting for an allele that was
                 *     then set aside);
                 *   - several are: none of them is Ensembl's to choose, so its
                 *     answer is not waited for either ("EGFR p.Glu746_Ala750del",
                 *     three variants, took 55-59 s to say so);
                 *   - none is, or ClinVar cannot say: Ensembl's answer is what
                 *     there is, and it is waited for as before.
                 */
                const namedIndel = Boolean(typedName) && isProteinVariant && !/c\./i.test(query) && !rerun
                    && !otherNameAsked && !parseProteinChange(query);
                if (namedIndel) {
                    namesAhead = consultOtherNames();
                    const ahead = await Promise.race([namesAhead, transcriptsPromise.then(() => null)]);
                    if (!isCurrentSearch()) return;
                    if (ahead && ahead.known) return runLookup(null, forOtherName(ahead.known));
                    if (ahead && (ahead.told.outcome === 'several' || ahead.told.outcome === 'described')) {
                        recoderSetAside = true;
                        LookupProgress.stepUnlessFailed('recoder', 'empty', 'not waited for — ClinVar lists the variants this name could be');
                    }
                }
                /*
                 * A substitution named on a gene symbol is another matter. Its
                 * alleles are single-base changes more often than not, and
                 * MyVariant lists those for any residue in half a second (see
                 * proteinSubstitutionAlleles) — where Ensembl took 3 to 17 s
                 * when it answered, and on a bad day did not: "KRAS Y64*" was
                 * 13 s, or 54 s and the codon alone. So MyVariant is asked:
                 *   - it lists alleles: those are the candidates, the same
                 *     ones whatever Ensembl is doing, and Ensembl is not
                 *     waited for;
                 *   - no single-base change gives the protein change: Ensembl
                 *     may still name the larger ones, and has until its first
                 *     attempt is over to do so. Where "X" was typed that
                 *     already settles how X is read, and it is not waited for
                 *     at all (unless its answer is in hand);
                 *   - MyVariant does not have the residue under that number,
                 *     or does not answer: Ensembl, as before.
                 */
                const substitution = Boolean(typedName) && isProteinVariant && !/c\./i.test(query) && !rerun && !recoderSetAside
                    ? parseProteinChange(query) : null;
                if (substitution) {
                    let listed = null;
                    try {
                        listed = await fetchProteinSubstitutionAlleles(typedName.gene, substitution);
                    } catch (errListed) {
                        console.log('[DEBUG] MyVariant residue query failed:', errListed);
                    }
                    if (!isCurrentSearch()) return;
                    const recoderInHand = () => lastRecoderResult.query === query && Boolean(lastRecoderResult.data);
                    if (listed && listed.residueKnown && listed.codon) residueCodon = { ...listed.codon, residue: substitution.pos };
                    if (listed && listed.alleles.length) {
                        allelesFromRecords = recoderShapedFromAlleles(query, listed.alleles);
                        // (Where Ensembl has answered already, its transcript rows
                        // are kept; the alleles are MyVariant's either way.)
                        if (!recoderInHand()) {
                            recoderSetAside = true;
                            recoderSetAsideWhy = 'MyVariant had listed the single-base changes that give this protein change';
                            LookupProgress.stepUnlessFailed('recoder', 'empty', listed.alleles.length === 1
                                ? 'not waited for — MyVariant lists the single-base change that gives this protein change'
                                : `not waited for — MyVariant lists the ${listed.alleles.length} single-base changes that give this protein change`);
                        }
                    } else if (listed && listed.residueKnown && !recoderInHand()) {
                        noSingleBaseChange = true;
                        const allowance = typedX ? 0 : Math.max(0, API_TIMEOUT_MS.recoder - (Date.now() - recoderAskedAt));
                        const answered = allowance > 0 && await Promise.race([
                            transcriptsPromise.then(() => true),
                            new Promise(resolve => setTimeout(() => resolve(false), allowance))
                        ]);
                        if (!isCurrentSearch()) return;
                        if (!answered || !recoderInHand()) {
                            recoderSetAside = true;
                            recoderSetAsideWhy = 'MyVariant had shown that no single-base change gives this protein change';
                            LookupProgress.stepUnlessFailed('recoder', 'empty', typedX
                                ? 'not waited for — MyVariant shows that no single-base change makes a stop here, which settles how "X" is read'
                                : 'not waited for further — no single-base change gives this protein change, and Ensembl has not said which larger ones do');
                        }
                    } else if (listed && listed.residueKnown) {
                        noSingleBaseChange = true;
                    }
                }
                // Nothing resolved without the recoder, so now its answer is genuinely
                // needed — wait for the in-flight call (this also guarantees
                // lastRecoderResult below reflects this query's attempt).
                if (!recoderSetAside) await transcriptsPromise;
                // (A newer lookup may have begun during that wait — and from here
                // on this one reads the recoder's last answer, which is shared.)
                if (!isCurrentSearch()) return;
                refuseStatedReferenceMismatch();
                // getTranscriptsList already asked the recoder for this exact query at
                // the start of the lookup (and fetchWithRetry exhausted its retries if
                // Ensembl was unwell) — reuse that answer instead of a second 12s-class
                // round trip. A cached failure stays a failure: recoderData remains
                // null and the free-text MyVariant fallback below takes over.
                if (allelesFromRecords) {
                    recoderData = allelesFromRecords;
                } else if (recoderSetAside) {
                    // (recoderData stays empty: the codon is where this goes.)
                } else if (lastRecoderResult.query === query) {
                    recoderData = lastRecoderResult.data;
                    if (!recoderData && lastRecoderResult.error) {
                        console.warn('Variant recoder failed earlier in this lookup; skipping retry', lastRecoderResult.error);
                    }
                } else {
                    try {
                        recoderData = await fetchVariantRecoder(query);
                    } catch (errRecoder) {
                        // Warn in console but don't immediately fail; we will attempt a free-text MyVariant search below.
                        console.warn('Variant recoder failed; will attempt free-text search', errRecoder);
                    }
                }
            } else {
                // Annotation already exists; continue to fetch annotation details.
                statusEl.textContent = 'Fetching annotation...';
            }
            if (recoderData && recoderData.length > 0) {
                console.log('[DEBUG] Recoder returned data:', recoderData);
                // Use recoderData to convert to a list of genomic variants (g. notation).
                // We intentionally ignore any rsIDs returned by the recoder to avoid
                // selecting alternate alleles based on SNP identifiers. Instead we build a list of
                // candidate genomic variants from hgvsg and spdi entries, then test them
                // against the expected protein change.
                // candidateVariants is defined in a higher scope (line ~1253) to allow reuse
                // in later fallbacks (e.g. free‑text search). Do not redeclare it here.
                // Convert each hgvsg/SPDI entry to MyVariant notation, lifting to hg19
                // ONLY when its accession says GRCh38. The GRCh37 recoder mirror emits
                // GRCh37 accessions (NC_000007.13), and the previous unconditional
                // liftoverHg38ToHg19() "mapped" those already-hg19 positions to a locus
                // hundreds of kb away — Ensembl's /map does not error on a coordinate
                // from the wrong assembly, it just answers wrongly. Every substitution
                // candidate was corrupted this way (indels escaped only because the
                // liftover helper's regex matches substitutions alone). Unknown
                // accessions conservatively keep the old lift-it behaviour.
                const convertCandidate = async (raw, converter, label) => {
                    try {
                        const mv = converter(raw);
                        const assembly = assemblyFromNcAccession(raw);
                        // The mitochondrial sequence is the same in both builds:
                        // there is nothing to lift (it used to be sent to /map twice).
                        if (assembly === 'GRCh37' || isMitochondrialAccession(raw)) {
                            console.log(`[DEBUG] Converted ${label} to MV:`, raw, '->', mv, '(already GRCh37)');
                            return mv;
                        }
                        const lifted = await liftoverHg38ToHg19(mv);
                        // A known-GRCh38 coordinate that came back unchanged was NOT
                        // converted (the helper only lifts substitutions, and returns
                        // its input on failure) — drop it rather than carry an hg38
                        // position mislabelled as hg19 into the cards.
                        if (assembly === 'GRCh38' && lifted === mv) {
                            console.log(`[DEBUG] Dropping unliftable GRCh38 ${label} candidate:`, raw);
                            return null;
                        }
                        console.log(`[DEBUG] Converted ${label} to MV and liftover:`, raw, '->', mv, '->', lifted);
                        return lifted;
                    } catch {
                        return null; // skip conversion errors
                    }
                };
                {
                    // Collect conversions first, then run them concurrently — the lifted
                    // (GRCh38) entries each cost an Ensembl /map round-trip and used to
                    // run strictly in series.
                    const conversions = [];
                    // (Which of the recoder's alleles each spelling is one of:
                    // an allele comes as HGVS and as SPDI, and those can differ.)
                    const conversionAllele = [];
                    // (Ensembl's own spelling of the name, where it has one: said, so
                    // that a Coding line that reads otherwise than typed is explained.)
                    const respelled = selectRecoderAlleles(recoderData, query).map(allele => recoderRespelling(allele, query)).find(Boolean);
                    if (respelled) {
                        LookupProgress.note('parse', `Ensembl gives this change as ${respelled.replace(/^[^:]+:/, '')} — `
                            + 'the same variant, written where HGVS places it');
                    }
                    selectRecoderAlleles(recoderData, query).forEach((sub, alleleIndex) => {
                        // hgvsg / spdi entries may be a string or an array
                        if (sub.hgvsg) {
                            const hgvsgList = Array.isArray(sub.hgvsg) ? sub.hgvsg : [sub.hgvsg];
                            for (const hgvsg of hgvsgList) {
                                conversions.push(convertCandidate(hgvsg, convertHgvsgToMyVariant, 'hgvsg'));
                                conversionAllele.push(alleleIndex);
                            }
                        }
                        if (sub.spdi) {
                            const spdiList = Array.isArray(sub.spdi) ? sub.spdi : [sub.spdi];
                            for (const spdi of spdiList) {
                                conversions.push(convertCandidate(spdi, convertSpdiToMyVariant, 'SPDI'));
                                conversionAllele.push(alleleIndex);
                            }
                        }
                        // (MyVariant's own ids, GRCh37 already: see recoderShapedFromAlleles.)
                        for (const id of [].concat(sub.myvariant || [])) {
                            conversions.push(Promise.resolve(id));
                            conversionAllele.push(alleleIndex);
                        }
                    });
                    (await Promise.all(conversions)).forEach((id, i) => {
                        if (!id) return;
                        candidateVariants.push(id);
                        if (!candidateAlleleIndex.has(id)) candidateAlleleIndex.set(id, conversionAllele[i]);
                    });
                }
                // Remove duplicates and ensure at least one candidate exists
                const uniqueCandidates = Array.from(new Set(candidateVariants));
                console.log('[DEBUG] Unique candidate variants (hg19 coordinates):', uniqueCandidates);
                // Expose uniqueCandidates globally for later fallback use (e.g. in free-text search)
                candidateVariants = uniqueCandidates;
                if (uniqueCandidates.length > 0) {
                    // Use targetProtGlobal (if set) to match candidate variants. This value is
                    // parsed from the user's query earlier (e.g. VAL600GLU).
                    let selectedAnn = null;
                    let selectedVar = null;
                    let firstAnn = null;
                    // Fetch every candidate's annotation concurrently (typically 1-5);
                    // the selection walk below still runs in the recoder's priority
                    // order, so the outcome matches the old sequential scan minus the
                    // serial MyVariant round-trips.
                    let candidateRecordsKnown = true;
                    const candidatesUnasked = [];
                    const candidateAnns = await Promise.all(uniqueCandidates.map(async (cand) => {
                        try {
                            const fetched = await fetchRecordForAllele(cand);
                            console.log('[DEBUG] Fetched annotation for candidate', cand);
                            return fetched;
                        } catch (candErr) {
                            console.log('[DEBUG] Annotation fetch error for candidate', cand);
                            // "No record" is an answer; anything else is not.
                            if (!candErr || !candErr.notFound) {
                                candidateRecordsKnown = false;
                                candidatesUnasked.push(cand);
                            }
                            return null;
                        }
                    }));
                    // Every candidate whose record fits the name, in the recoder's
                    // order; the first of them is the one taken...
                    const fitting = [];
                    for (let candIdx = 0; candIdx < uniqueCandidates.length; candIdx++) {
                        const cand = uniqueCandidates[candIdx];
                        const ann = candidateAnns[candIdx];
                        if (!ann) continue;
                        if (!firstAnn) {
                            firstAnn = ann;
                            selectedVar = cand;
                        }
                        const needsTranscriptMatch = Boolean(targetCdnaGlobal || targetProtGlobal);
                        // (For a name on a protein accession it is Ensembl that says
                        // the allele is that change on that protein; a record of the
                        // allele is then a record of the variant named. Without this
                        // no record ever "fitted" such a name, and of two alleles on
                        // record the first one Ensembl listed was shown.)
                        const namedByEnsembl = () => Boolean(proteinAccession)
                            && recoderAlleleNamesProtein(selectRecoderAlleles(recoderData, query)[candidateAlleleIndex.get(cand)], query);
                        if (!needsTranscriptMatch || hitMatchesVariantQuery(ann, query) || namedByEnsembl()) fitting.push({ id: cand, record: ann });
                    }
                    if (fitting.length) {
                        // ...unless a protein-level name has records for more than
                        // one ALLELE (see rankAllelesOnRecord): then the best
                        // documented, and the card names the others.
                        const perAllele = new Map();
                        for (const entry of fitting) {
                            const allele = candidateAlleleIndex.has(entry.id) ? candidateAlleleIndex.get(entry.id) : entry.id;
                            if (!perAllele.has(allele)) perAllele.set(allele, entry);
                        }
                        let chosen = fitting[0];
                        const proteinLevel = isProteinVariant && !/c\./i.test(query);
                        let others = [];
                        let tied = false;
                        if (proteinLevel && perAllele.size > 1) {
                            const ranking = rankAllelesOnRecord([...perAllele.values()]);
                            chosen = ranking.ranked[0];
                            others = ranking.ranked.slice(1).map(entry => entry.id);
                            tied = ranking.tied;
                            LookupProgress.note('recoder', `${ranking.ranked.length} alleles on record for this protein change — showing `
                                + `${tied ? 'one of them' : 'the best documented'}, ${chosen.id}`);
                        }
                        selectedAnn = chosen.record;
                        selectedVar = chosen.id;
                        /*
                         * ...and unless MyVariant could not be asked about another
                         * of its alleles. The one that did come with a record was
                         * then shown as THE variant, with nothing said: "KRAS Y64*"
                         * was c.192C>G or c.192C>A according to which of the two
                         * requests had failed. It is still shown — it is on record —
                         * but the card names the alleles nobody could be asked
                         * about. (Found in review.)
                         */
                        const unasked = proteinLevel && candidatesUnasked.length
                            ? allelesNotAskedAbout(uniqueCandidates, candidateAnns, candidatesUnasked,
                                id => (candidateAlleleIndex.has(id) ? candidateAlleleIndex.get(id) : id))
                            : [];
                        if (unasked.length) {
                            LookupProgress.note('recoder', `MyVariant could not be asked about ${unasked.length === 1 ? 'another allele' : `${unasked.length} other alleles`} `
                                + `that give${unasked.length === 1 ? 's' : ''} this protein change — showing ${chosen.id}, which is on record`);
                        }
                        if (others.length || unasked.length) allelesOnRecord = { others, tied, unasked };
                    }
                    // The recoder can resolve an exact HGVS expression even when
                    // MyVariant omits that transcript's annotation. Its mapped
                    // genomic allele remains authoritative, not a text search hit.
                    if (!selectedAnn && firstAnn && uniqueCandidates.length === 1) {
                        selectedAnn = firstAnn;
                    }
                    // A protein-level name with nothing on record for any allele it
                    // could be: is one of them the variant, or only the codon known?
                    // (On a gene symbol the codon is found through the gene; on a
                    // protein accession, on the protein itself.)
                    if (proteinAccession) accessionTranslation = translationForProteinName(selectRecoderAlleles(recoderData, query), query);
                    const proteinOnly = isProteinVariant && !/c\./i.test(query) && !rerun
                        && (Boolean(typedName) || Boolean(accessionTranslation));
                    // First, though: the allele(s) are Ensembl's way of producing
                    // the protein change, and the variant people mean by the name
                    // can be another. "CFTR F508del" comes back as c.1522_1524del
                    // (TTT removed); the variant known as F508del is
                    // c.1521_1523del (CTT) — a different allele, the same protein,
                    // and the one with the record. ClinVar's names say which.
                    // For a deletion, duplication or frameshift they were asked
                    // while Ensembl was working (namesAhead). For a substitution
                    // they are asked when MyVariant holds no record for what
                    // Ensembl gave: an allele on record is what a substitution's
                    // name means, and that is most lookups.
                    if (proteinOnly && typedName && (namesAhead || (!otherNameAsked && !firstAnn))) {
                        const { known, told } = await (namesAhead || consultOtherNames());
                        namesAhead = null;
                        if (!isCurrentSearch()) return;
                        // (MyVariant gives a record's ClinVar block as one object, or as several.)
                        const inHand = [].concat((selectedAnn && selectedAnn.clinvar) || []).map(block => String((block && block.variant_id) || ''));
                        if (known && !inHand.includes(known.id)) return runLookup(null, forOtherName(known));
                        if (known) LookupProgress.step('clinvarName', 'ok', `ClinVar knows this variant as "${typedName.name}"`);
                        else otherNamesSettledNothing(known, told);
                    }
                    // Several variants ClinVar knows by the name, or with that
                    // protein change: which of them Ensembl happens to give is
                    // not the user's choice. The codon, with each a link.
                    const reading = !proteinOnly ? 'allele' : nameShared ? 'shared' : proteinNameReading({
                        typedX,
                        alleles: selectRecoderAlleles(recoderData, query).length,
                        candidates: uniqueCandidates,
                        onRecord: Boolean(firstAnn),
                        recordsKnown: candidateRecordsKnown
                    });
                    if (reading === 'shared') {
                        LookupProgress.step('recoder', 'empty', 'its allele is one of several ClinVar has for this name — not shown as the variant');
                        recoderSetAside = true;
                        recoderData = null;
                        transcriptsFromRecoder = [];
                        candidateVariants = [];
                    } else if (selectedAnn) {
                        gVariant = selectedVar;
                        annotation = selectedAnn;
                        console.log('[DEBUG] Selected candidate variant after scanning:', gVariant);
                    } else if (reading !== 'allele') {
                        // Not the first of them, as it used to be: the codon, by the
                        // route a name Ensembl cannot resolve takes (below).
                        // (Listed in one order whatever order Ensembl gave them in: it
                        // changes between calls, and the note read differently each time.)
                        proteinNameOpen = { reading, alleles: distinctAlleleSpellings(uniqueCandidates).sort(), recordsKnown: candidateRecordsKnown };
                        LookupProgress.step('recoder', 'empty', reading === 'any-residue'
                            ? 'a stop here takes more than one base change — "X" read as any amino acid'
                            : `${proteinNameOpen.alleles.length} different nucleotide changes give this protein change, `
                                + (candidateRecordsKnown ? 'none on record' : 'and MyVariant could not be asked which is on record'));
                        recoderData = null;
                        transcriptsFromRecoder = [];
                        candidateVariants = [];
                    } else {
                    // Even if no annotation was found for any candidate, use the first candidate variant as the
                    // genomic representation. This ensures that g. is populated with a proper genomic HGVS
                    // notation rather than echoing the original non-genomic query.
                    if (uniqueCandidates && uniqueCandidates.length > 0) {
                        gVariant = uniqueCandidates[0];
                        // (MyVariant not answering is not MyVariant having nothing.)
                        if (!candidateRecordsKnown) {
                            LookupProgress.step('myvariant', 'warn', 'could not be asked for a record of this allele — it is shown without one');
                        }
                    }
                    }
                    // The adopted candidate has to be proven the same allele as a
                    // genomic input before it is shown. Start that now so it runs
                    // alongside the remaining lookups (a no-op for transcript-level
                    // queries and for a candidate spelled exactly like the input).
                    checkResolvedAllele(gVariant);
                }
            }
            // If no annotation yet, or recoder failed, attempt a free-text MyVariant search.
            // However, protein-only variants rarely succeed with a MyVariant.info free-text query.
            // If recoder returned some transcript data but annotation remains null, proceed with a fallback display
            if (!annotation) {
                // Attempt a fallback using recoder transcripts if available. If the initial transcript list
                // is empty but the recoder returned data, extract hgvsc/hgvsp entries directly from
                // recoderData. This covers cases where getTranscriptsList failed but recoderData exists.
                if ((!transcriptsFromRecoder || transcriptsFromRecoder.length === 0) && recoderData && recoderData.length > 0) {
                    try {
                        const allele = selectRecoderAlleles(recoderData, query)[0];
                        if (allele) transcriptsFromRecoder = transcriptsFromRecoderAllele(allele);
                    } catch {
                        // ignore errors during extraction
                    }
                }
                // ...or the allele is known all the same: MyVariant listed it as the
                // single-base change that gives the protein change (see
                // proteinSubstitutionAlleles), and has no record of it — or could
                // not be asked for one. That list has no transcript rows; VEP
                // supplies them. Without this, "KRAS Q61X" with the allele's
                // record unfetchable came out as the codon and "which nucleotide
                // change a stop here would be could not be looked up" — after it
                // had been. (Found in review.)
                const listedAllele = Boolean(allelesFromRecords) && recoderData === allelesFromRecords
                    && candidateVariants.length === 1 && gVariant === candidateVariants[0] && isGenomicVariant(gVariant);
                if ((transcriptsFromRecoder && transcriptsFromRecoder.length > 0) || listedAllele) {
                    /*
                     * At this point the variant_recoder successfully returned transcript‑level cDNA/protein
                     * annotations but we were unable to retrieve a genomic annotation from MyVariant.info.
                     * MyVariant.info does not index every large delins variant in g. notation, but it does
                     * sometimes provide minimal annotations keyed off of the transcript:cDNA HGVS string. To
                     * maximise our chances of finding an annotation, attempt a query to MyVariant.info using
                     * the canonical transcript:cDNA combination. If a hit is found, use the resulting
                     * _id (which may be a g. representation) to retrieve a full annotation. Otherwise we
                     * fall back to a minimal annotation using the original query.
                     */
                    let foundViaTranscript = false;
                    try {
                        // Determine canonical transcript index. Supply a dummy source so that
                        // selectCanonicalTranscript can apply its scoring correctly. If the function
                        // throws or is unavailable, simply default to the first transcript.
                        let canonicalIdx = 0;
                        try {
                            const candidatesForCanonical = transcriptsFromRecoder.map(t => {
                                return { transcript: t.transcript, cDNA: t.cDNA, protein: t.protein, source: 'root' };
                            });
                            canonicalIdx = selectCanonicalTranscript(candidatesForCanonical, targetProtGlobal);
                            if (typeof canonicalIdx !== 'number' || canonicalIdx < 0 || canonicalIdx >= transcriptsFromRecoder.length) {
                                canonicalIdx = 0;
                            }
                        } catch {
                            canonicalIdx = 0;
                        }
                        const canonical = transcriptsFromRecoder[canonicalIdx];
                        if (canonical && canonical.transcript && canonical.cDNA) {
                            const transcriptQuery = `${canonical.transcript}:${canonical.cDNA}`;
                            let hit = await queryMyVariantById(transcriptQuery, gVariant);
                            console.log('[DEBUG] Transcript‑level MyVariant search for', transcriptQuery, 'returned', hit);
                            // If no hit and there is a space or colon, try replacing colon with space as fallback
                            if (!hit && transcriptQuery.includes(':')) {
                                const altQuery = transcriptQuery.replace(/:/g, ' ');
                                hit = await queryMyVariantById(altQuery, gVariant);
                                console.log('[DEBUG] Transcript‑level MyVariant search for', altQuery, 'returned', hit);
                            }
                            if (hit && hit._id) {
                                // With a genomic allele already resolved the hit had to
                                // carry that very id, so it is taken as that allele.
                                // Otherwise it was found by its name.
                                if (normalizedGenomicId(gVariant)) {
                                    annotation = await fetchRecordForAllele(hit._id);
                                    gVariant = hit._id;
                                    foundViaTranscript = true;
                                } else {
                                    const adopted = await adoptNamedHit(hit);
                                    if (adopted) {
                                        gVariant = adopted.gVariant;
                                        annotation = adopted.annotation;
                                        foundViaTranscript = true;
                                    }
                                }
                            }
                        }
                    } catch (transcriptSearchErr) {
                        console.log('[DEBUG] Transcript‑level MyVariant search error:', transcriptSearchErr);
                    }
                    if (!foundViaTranscript) {
                        // Either no hit was found or an error occurred. Build a minimal annotation object to
                        // display the transcript information returned by the variant_recoder. Set _id to
                        // the normalised query so that users see the identifier they entered. Also attempt
                        // to populate the gene name from the query to support summary display.
                        annotation = { _id: query };
                        // Attempt to determine the gene symbol for the minimal annotation.  First
                        // extract a leading token from the normalised query (before any colon or space).
                        let geneName = null;
                        // A genomic query names a sequence, not a gene: what sits in
                        // front of ":g." is "chr16", "7" or an accession, and reading it
                        // as a symbol put "CHR16" on the Variant card and sent it to
                        // every gene-level source. Only a transcript-level query
                        // ("TSC2:c.…") leads with something that can be a gene.
                        if (!isGenomicVariant(query)) {
                            const m = query.match(/^(\w+)[:\s]/);
                            if (m) {
                                geneName = m[1].toUpperCase();
                            }
                        }
                        // If the extracted geneName begins with a chromosome prefix (e.g. "CHR7") or
                        // appears to be an accession (NC_), treat it as unreliable.  Prefer the
                        // gene hint captured from the user's original input, if available.
                        const looksLikeChrom = geneName && /^CHR[0-9XYMT]+$/i.test(geneName);
                        const looksLikeAccession = geneName && /^(?:N[CMRP]_\d|ENS[GPT]\d|LRG_\d)/.test(geneName);
                        if ((looksLikeChrom || looksLikeAccession || !geneName) && geneHintGlobal) {
                            geneName = geneHintGlobal;
                        }
                        if (geneName && !/^(?:N[CMRP]_\d|ENS[GPT]\d|LRG_\d)/.test(geneName)) {
                            annotation.dbnsfp = { genename: geneName };
                        }
                        // MyVariant.info has nothing for this variant, so the summary would
                        // show "Effect: N/A" — common for indels it does not index. VEP knows
                        // the consequence for any variant the recoder could resolve, so ask it
                        // rather than leaving the field blank. It also reports the genomic
                        // location, which recovers g. when the recoder gave us no candidate.
                        try {
                            const vepRes = await fetchLookupVep(isGenomicVariant(gVariant) ? gVariant : query);
                            if (vepRes && vepRes.mostSevere) {
                                annotation.cadd = Object.assign({}, annotation.cadd, { consequence: vepRes.mostSevere });
                            }
                            if (!isGenomicVariant(gVariant) && vepRes && vepRes.gVariant) {
                                gVariant = vepRes.gVariant;
                            }
                            // Neither the query nor a pasted gene column named the
                            // gene. VEP has just said which gene this variant sits in,
                            // which is what the Variant card, the transcript pairing
                            // below and every gene-level card need.
                            if (!annotation.dbnsfp && vepRes) {
                                const vepGene = await resolveGeneSymbolFromVep(vepRes.consequences, recoderData, vepRes.mostSevere);
                                if (vepGene && !isChromosomeLikeGeneSymbol(vepGene)) {
                                    annotation.dbnsfp = { genename: vepGene };
                                }
                            }
                        } catch (vepEffectErr) {
                            console.log('[DEBUG] VEP consequence lookup for minimal annotation failed:', vepEffectErr);
                        }
                    }
                } else if (!isProteinVariant) {
                    // Attempt a free-text MyVariant lookup for non-protein variants
                    statusEl.textContent = 'Searching MyVariant.info...';
                    try {
                        // Attempt free-text search by the query itself. If no hit, try replacing ':' with ' ' as many
                        // free-text queries expect a space between gene and HGVS.
                        let hit = await queryMyVariantById(query);
                        console.log('[DEBUG] Free-text MyVariant search for', query, 'returned', hit);
                        if (!hit && query.includes(':')) {
                            const altQuery = query.replace(/:/g, ' ');
                            hit = await queryMyVariantById(altQuery);
                            console.log('[DEBUG] Free-text MyVariant search for', altQuery, 'returned', hit);
                        }
                        // A hit for a genomic query carries that very id and is taken as
                        // that allele; any other hit was found by its name. Either way a
                        // record that holds nothing for the allele wanted is no hit.
                        let adopted = null;
                        if (hit && hit._id) {
                            if (normalizedGenomicId(query)) {
                                try {
                                    adopted = { gVariant: hit._id, annotation: await fetchRecordForAllele(hit._id) };
                                } catch (errRecord) {
                                    if (!errRecord || !errRecord.notFound) throw errRecord;
                                }
                            } else {
                                adopted = await adoptNamedHit(hit);
                            }
                        }
                        if (adopted) {
                            gVariant = adopted.gVariant;
                            annotation = adopted.annotation;
                        } else {
                            // If free-text search fails, attempt to use alternate g. notations derived from Ensembl
                            // Some complex delins variants are indexed by MyVariant using a delins range rather than a simple ref>alt substitution.
                            let altFound = false;
                            if (typeof candidateVariants !== 'undefined' && candidateVariants.length > 0) {
                                for (const cv of candidateVariants) {
                                    try {
                                        const ann = await fetchRecordForAllele(cv);
                                        if (ann && ann._id) {
                                            gVariant = ann._id;
                                            annotation = ann;
                                            altFound = true;
                                            console.log('[DEBUG] Found annotation via alternate candidate variant', cv, ann);
                                            break;
                                        }
                                    } catch {}
                                }
                            }
                            if (!altFound) {
                                // As a last resort, attempt to query the Ensembl VEP HGVS endpoint on the GRCh37 server
                                // to retrieve transcript consequences for this genomic variant. This helps cover cases
                                // where MyVariant.info does not index the deletion/indel but Ensembl VEP still recognises it.
                                LookupProgress.step('vep', 'running');
                                let lastResortVepError = null;
                                try {
                                    // Use the currently normalised gVariant if available; otherwise fall back to the original query.
                                    const hgvsForVep = gVariant || query;
                                    const vepRes = await fetchLookupVep(hgvsForVep);
                                    if (!isCurrentSearch()) return;
                                    const vepConsequences = vepRes.consequences || [];
                                    LookupProgress.step('vep', vepConsequences.length ? 'ok' : 'empty',
                                        vepConsequences.length ? vepRes.mostSevere || 'resolved' : 'no consequences');
                                    if (vepConsequences.length > 0) {
                                        // Build a minimal annotation using the first gene symbol from the VEP data. The dbnsfp
                                        // genename field is used for summary display. The _id is set to the original query.
                                        annotation = { _id: query };
                                        // VEP resolved the variant, so it knows where it is. Without this
                                        // the g. field keeps echoing the user's cDNA query and every
                                        // coordinate-derived card (UCSC, ClinVar region, gnomAD, SpliceAI)
                                        // stays dark even though the variant was successfully resolved.
                                        const alleleFromVep = !isGenomicVariant(gVariant) && Boolean(vepRes.gVariant);
                                        if (alleleFromVep) gVariant = vepRes.gVariant;
                                        // Where it is VEP that said which allele this is, MyVariant has
                                        // not been asked about it yet, and may well hold a record: this
                                        // route is for names the other services did not place, not for
                                        // variants nobody has seen. BRAF V600E typed on an older version
                                        // of its transcript ("NM_004333.4:c.1799T>A") came out "Clinical
                                        // significance: N/A", with no rsID and no frequency, whenever
                                        // Ensembl answered before NCBI did.
                                        let record = null;
                                        if (alleleFromVep) {
                                            LookupProgress.step('myvariant', 'running');
                                            try {
                                                record = await fetchRecordForAllele(gVariant);
                                                LookupProgress.step('myvariant', 'ok', 'annotation found');
                                            } catch (errRecord) {
                                                // No record is the routine answer for an indel; MyVariant
                                                // not answering leaves VEP's rows, which is what there was.
                                                LookupProgress.step('myvariant', errRecord && errRecord.notFound ? 'empty' : 'fail',
                                                    errRecord && errRecord.notFound ? 'no record for this variant' : describeUpstreamFailure(errRecord));
                                            }
                                            if (!isCurrentSearch()) return;
                                        }
                                        if (record) annotation = record;
                                        let geneSym = await resolveGeneSymbolFromVep(vepConsequences, recoderData, vepRes.mostSevere);
                                        // If upstream sources still do not provide a usable gene symbol,
                                        // then use the optional user hint as the final fallback.
                                        if ((!geneSym || isChromosomeLikeGeneSymbol(geneSym)) && geneHintGlobal) {
                                            geneSym = geneHintGlobal;
                                        }
                                        // Last resort: a gene-prefixed query ("TSC2:c.4952delA") names the
                                        // gene outright, which beats leaving the card blank.
                                        if (!geneSym || isChromosomeLikeGeneSymbol(geneSym)) {
                                            const queryGene = (query.match(/^([A-Za-z][A-Za-z0-9-]*)\s*:/) || [])[1];
                                            if (queryGene && !isChromosomeLikeGeneSymbol(queryGene)) geneSym = queryGene.toUpperCase();
                                        }
                                        // (A record says these itself.)
                                        if (geneSym && !record) {
                                            annotation.dbnsfp = { genename: geneSym };
                                        }
                                        // Expose the most severe consequence so the summary can display an Effect
                                        // (e.g. "inframe_deletion") instead of N/A for VEP-only variants.
                                        if (vepRes.mostSevere && !record) {
                                            annotation.cadd = Object.assign({}, annotation.cadd, { consequence: vepRes.mostSevere });
                                        }
                                        // Populate transcriptsFromRecoder with the cDNA (hgvsc) and protein (hgvsp)
                                        // notations returned by VEP so the summary can display c./p. and select a
                                        // canonical isoform. Split the "accession:change" strings into a transcript
                                        // accession plus the c./p. portion, matching the shape used elsewhere. Skip
                                        // consequences without an hgvsc (e.g. neighbouring upstream/downstream genes).
                                        transcriptsFromRecoder = transcriptsFromVep(vepConsequences, vepRes);
                                        altFound = true;
                                    }
                                } catch (vepErr) {
                                    if (!isCurrentSearch()) return;
                                    // Record the reason before falling through: the error thrown
                                    // below depends on whether this was an outage or a real miss.
                                    LookupProgress.step('vep', 'fail', describeUpstreamFailure(vepErr));
                                    if (vepErr && vepErr.retryable) LookupProgress.markUpstreamOutage('vep');
                                    lastResortVepError = vepErr;
                                }
                                if (!altFound) {
                                    /*
                                     * A lookup that is no longer the current one stops here.
                                     * What follows reads the recoder's last answer — shared
                                     * with the newer lookup — and can run the lookup AGAIN for
                                     * another reading of the name: "MECP2 c.474G>C", overtaken
                                     * by "BRAF V600E" while its last fallback was out, went on
                                     * to its second pass and took the page — MECP2's result
                                     * under a box that said BRAF V600E, whose own lookup never
                                     * showed. (Found in review.)
                                     */
                                    if (!isCurrentSearch()) return;
                                    // The name itself was rejected: say what is wrong with it.
                                    const wrongBase = lastRecoderResult.query === query ? referenceBaseRejection(lastRecoderResult.error) : null;
                                    if (wrongBase) {
                                        const where = (query.match(/^[^:]+/) || [''])[0];
                                        const change = query.slice(query.indexOf(':') + 1);
                                        // Not a change on this transcript — but the gene has
                                        // another the clinic counts on: read the name there.
                                        if (nameReadOn && nameReadOn.untried && nameReadOn.untried.length) {
                                            const [next, ...rest] = nameReadOn.untried;
                                            return runLookup(null, rerunWith({
                                                query: `${next}:${change}`,
                                                gene: nameReadOn.gene,
                                                readOn: {
                                                    ...nameReadOn,
                                                    accession: next,
                                                    basis: `a MANE Plus Clinical transcript of ${nameReadOn.gene}`,
                                                    alternatives: [],
                                                    untried: rest,
                                                    rejected: nameReadOn.rejected.concat({ accession: nameReadOn.accession,
                                                        basis: nameReadOn.basis, actual: wrongBase.actual, stated: wrongBase.stated })
                                                }
                                            }));
                                        }
                                        LookupProgress.step('recoder', 'fail', `${where} has ${wrongBase.actual} there, not ${wrongBase.stated}`);
                                        if (LookupProgress.stateOf('vep') === 'fail') LookupProgress.step('vep', 'empty', 'not asked further — the name does not fit');
                                        let message = nameReadOn
                                            ? `${nameReadOn.typed} is not a change on ${nameReadOn.accession}, ${nameReadOn.basis}: `
                                                + `the reference base at that position is ${wrongBase.actual}, not ${wrongBase.stated}.`
                                            : `${query} names a reference base that is not there: ${where} has ${wrongBase.actual} at that position, not ${wrongBase.stated}.`;
                                        if (nameReadOn) {
                                            for (const earlier of nameReadOn.rejected || []) {
                                                message += ` Nor on ${earlier.accession}, ${earlier.basis} (${earlier.actual} there).`;
                                            }
                                            const tried = [nameReadOn.accession].concat((nameReadOn.rejected || []).map(r => r.accession));
                                            const elsewhere = transcriptsWithReferenceBase(nameSearchHits, change, tried);
                                            message += ' The name may be counted on another transcript — enter it with that transcript\'s accession'
                                                + (elsewhere.length
                                                    ? ` (${elsewhere.slice(0, 3).map(acc => `${acc}:${change}`).join(' or ')} — the base there is ${wrongBase.stated}).`
                                                    : ' (NM_…:c.…).');
                                        } else {
                                            message += ' Check the position, the base and the transcript version.';
                                        }
                                        throw new Error(message);
                                    }
                                    // A transcript version newer than GRCh37's annotation, which
                                    // NCBI could not place on GRCh37 either. Ensembl reads the
                                    // accession without its version as the one it has: look that
                                    // up, and say so. (Once: the second pass does not come here.)
                                    const tooNew = lastRecoderResult.query === query ? unknownTranscriptVersion(lastRecoderResult.error) : '';
                                    if (tooNew && query.startsWith(`${tooNew}:`) && !(rerun && rerun.versionDropped === tooNew)) {
                                        return runLookup(null, rerunWith({
                                            query: query.replace(tooNew, tooNew.replace(/\.\d+$/, '')),
                                            gene: geneHintGlobal || '',
                                            readOn: nameReadOn,
                                            versionDropped: tooNew
                                        }));
                                    }
                                    /*
                                     * Any other name that was read and refused — by the recoder,
                                     * or by VEP, which reads names the same way — and that nobody
                                     * else placed. That is an answer about the name. It used to
                                     * get the words of a failure to answer: "chr12:g.25398280_
                                     * 25398285insCCA" (an insertion between positions five apart)
                                     * ended in "Ensembl … failed. Please retry in a moment."
                                     */
                                    const recoderRefusal = lastRecoderResult.query === query ? nomenclatureRefusal(lastRecoderResult.error) : null;
                                    const vepRefusal = nomenclatureRefusal(lastResortVepError);
                                    if (recoderRefusal !== null || vepRefusal !== null) {
                                        const reason = recoderRefusal || vepRefusal || '';
                                        const said = `refused the name${reason ? ` — ${reason}` : ''}`;
                                        if (recoderRefusal !== null) {
                                            LookupProgress.step('recoder', 'fail', said);
                                            if (LookupProgress.stateOf('vep') === 'fail') LookupProgress.step('vep', 'empty', 'not asked further — the name was refused');
                                        } else {
                                            LookupProgress.step('vep', 'fail', said);
                                        }
                                        // A gene Ensembl does not have by that name may be one
                                        // NCBI knows it as another name for (KRAS2 for KRAS). It
                                        // was asked about the name when the lookup began, for the
                                        // gene's standard transcript: this seldom waits.
                                        let knownAs = null;
                                        const unknownName = nameUnknownToEnsembl(reason);
                                        if (unknownName) {
                                            try {
                                                const listed = await settledWithin(Promise.resolve().then(() => fetchClinicalTranscripts(unknownName)),
                                                    API_TIMEOUT_MS.maneLabel, 'NCBI did not say whose name that is in time');
                                                knownAs = listed ? listed.knownAs : null;
                                            } catch {
                                                // Not known: the message says what Ensembl said.
                                            }
                                            if (!isCurrentSearch()) return;
                                        }
                                        throw refusedNameError(query, reason, knownAs);
                                    }
                                    // Nothing resolved. Which message is correct depends entirely on
                                    // *why* nothing resolved, so ask the progress panel rather than
                                    // assuming the user mistyped a coordinate: an Ensembl 503 used to
                                    // be reported as an invalid reference allele.
                                    throw buildLookupFailureError();
                                }
                            }
                        }
                    } catch (errSearch) {
                        console.log('[DEBUG] Free-text MyVariant search error:', errSearch);
                        // Re-wrapping used to drop the outage flag, so an Ensembl 503 was
                        // reported to the user as a plain lookup failure. Keep the original
                        // error when it already carries a diagnosis.
                        if (errSearch && (errSearch.upstreamOutage || errSearch.retryable)) throw errSearch;
                        throw new Error(errSearch.message || 'Variant not found');
                    }
                } else {
                    // Protein-only query the recoder could not resolve. This is not a
                    // transient failure for a whole class of input: Ensembl rejects
                    // frameshifts outright ("Frameshifts are not supported for HGVS
                    // protein input") and cannot derive a nucleotide change for a
                    // multi-residue delins — because none is determined. p.N1651Mfs*21
                    // can arise from many different indels.
                    //
                    // The codon *is* determined, so resolve that much rather than failing
                    // the lookup outright: the user still gets the right locus, the UCSC
                    // link, ClinVar's variants in that region, and every gene-level card.
                    // The allele-dependent cards stay empty, which is the honest answer.
                    //
                    // Before settling for the codon: a protein name does not
                    // determine the allele, but ClinVar may list exactly one
                    // variant of the gene under it (p.Gln1756ProfsTer74 is 5382insC
                    // and nothing else). Then that variant is what was meant.
                    if (!renamed && typedName && (namesAhead || !otherNameAsked)) {
                        const { known, told } = await (namesAhead || consultOtherNames());
                        namesAhead = null;
                        if (!isCurrentSearch()) return;
                        if (known) return runLookup(null, forOtherName(known));
                        otherNamesSettledNothing(known, told);
                    }
                    // "G12X" that came to no allele: X is left as what it is in
                    // HGVS, any amino acid, rather than shown as the stop it was
                    // provisionally read as.
                    // (Not where it WAS a stop: one base makes one, but there are
                    // several alleles; or ClinVar knows variants by the stop's name.)
                    if (typedX && !nameShared && !(proteinNameOpen && proteinNameOpen.reading === 'undetermined')) {
                        // (MyVariant having shown that no single base makes a stop
                        // here is the same finding Ensembl's alleles lead to; what
                        // it leaves unsaid is whether a larger change is on record.)
                        if (!proteinNameOpen) {
                            proteinNameOpen = noSingleBaseChange
                                ? { reading: 'any-residue', alleles: [], recordsKnown: false }
                                : { reading: 'x-unsettled', alleles: [] };
                        }
                        proteinNameOpen.stop = (query.match(/p\.[^\s:]+/i) || [])[0] || '';
                        query = query.replace(/Ter$/, 'Xaa');
                        // (and the stop is not what ClinVar or PubMed is asked about)
                        targetProtGlobal = null;
                        LookupProgress.note('parse', 'in the end as any amino acid (Xaa), not as a stop');
                    } else if (noSingleBaseChange && !proteinNameOpen && !nameShared) {
                        // More than one base, and nobody said which: why only the codon.
                        proteinNameOpen = { reading: 'no-single-base', alleles: [] };
                    }
                    const proteinBody = (query.match(/p\.[^\s:]+/i) || [])[0] || '';
                    const residues = parseProteinResidueRange(proteinBody);
                    let geneForCodon = geneHintGlobal
                        || (query.match(/^([A-Za-z][A-Za-z0-9-]*)\s*:/) || [])[1]
                        || '';
                    // (An Ensembl id without its version reads like a symbol. It
                    // is not one: "ENSP00000256078:p.Gly12Ter" came out as "Gene:
                    // ENSP00000256078", and every gene-level source was asked
                    // about that. Found in review.)
                    if (/^(?:ENS[GPT]\d|LRG_?\d)/i.test(geneForCodon) || isChromosomeLikeGeneSymbol(geneForCodon)) geneForCodon = '';
                    let codonRegion = null;
                    if (residues && accessionTranslation) {
                        // On the accession's own protein, and its gene from whoever
                        // issued the accession. (Shown as the accession typed.)
                        statusEl.textContent = 'Resolving codon position…';
                        const [region, symbol] = await Promise.all([
                            resolveTranslationRegion(accessionTranslation, residues.start, residues.end),
                            geneForCodon ? Promise.resolve(geneForCodon) : fetchGeneOfProteinAccession(proteinAccession)
                        ]);
                        if (!isCurrentSearch()) return;
                        codonRegion = region && { ...region, transcript: proteinAccession };
                        geneForCodon = symbol || '';
                    } else if (residues && geneForCodon) {
                        statusEl.textContent = 'Resolving codon position…';
                        codonRegion = await resolveProteinCodonRegion(geneForCodon, residues.start, residues.end);
                        if (!isCurrentSearch()) return;
                        // Ensembl not placing it either: the residue's own records
                        // say where its codon is (see proteinSubstitutionAlleles) —
                        // as much of it as they place. A base none of them is at
                        // is not assumed to lie next to the others.
                        if (!codonRegion && residueCodon && residues.start === residueCodon.residue && residues.end === residueCodon.residue) {
                            codonRegion = { chrom: residueCodon.chrom, start: residueCodon.start, end: residueCodon.end,
                                transcript: residueCodon.transcript, protein: '', bases: residueCodon.bases };
                            LookupProgress.note('parse', residueCodon.bases < 3
                                ? `${residueCodon.bases} of the codon's three bases placed from MyVariant's records of the residue `
                                    + `(none places the other${residueCodon.bases === 2 ? '' : 's'}) — Ensembl did not answer`
                                : 'codon placed from MyVariant\'s records of the residue — Ensembl did not answer');
                        }
                    }
                    if (!codonRegion) {
                        throw new Error(
                            `Could not resolve ${query} to a genomic position. Protein notation does not `
                            + 'determine a nucleotide change — Ensembl does not support frameshift protein '
                            + 'input, and a delins spanning several residues has no unique coding change. '
                            + 'Try the cDNA (c.) or genomic (g.) notation for this variant.'
                        );
                    }
                    // A bare span, not a variant: parseGenomicHgvs reads this as type
                    // 'region', so position-based cards light up and allele-based ones
                    // correctly report nothing.
                    gVariant = `chr${codonRegion.chrom.replace(/^chr/i, '')}:g.${codonRegion.start}_${codonRegion.end}`;
                    codonOnlyResolutionGlobal = {
                        proteinChange: proteinBody,
                        residueStart: residues.start,
                        residueEnd: residues.end,
                        transcript: codonRegion.transcript,
                        protein: codonRegion.protein,
                        // (How many of the codon's bases the span holds, where it
                        // is not all three: see residueCodon.)
                        placedBases: codonRegion.bases && codonRegion.bases < 3 ? codonRegion.bases : 0,
                        open: proteinNameOpen
                    };
                    annotation = { _id: query };
                    if (geneForCodon) annotation.dbnsfp = { genename: geneForCodon.toUpperCase() };
                    transcriptsFromRecoder = [{
                        transcript: codonRegion.transcript,
                        cDNA: '',
                        protein: proteinBody
                    }];
                }
            }
            // The recoder may still be in flight when the annotation was resolved
            // without it (direct MyVariant hit). Give it a short grace so a healthy
            // Ensembl still contributes RefSeq transcript nomenclature to the
            // Variant card, but never let a sick one hold the finished result page
            // hostage — the dbNSFP fallback renders the correct canonical without it.
            //
            // VEP works from the allele alone and its rows are the ones shown
            // whenever it answers, so it is asked as soon as the allele is known
            // (the call is memoised) rather than after this wait — and once it has
            // answered there is nothing left to wait for: the recoder's rows only
            // ever stood in until VEP's arrived.
            // The MANE lookup for the record's gene starts here too, so the
            // "(MANE Select)" label is usually ready by the time it is wanted.
            // Names asked ahead that no step above has looked at (a route that
            // needed neither the candidates nor the codon): they still count.
            if (namesAhead) {
                const { known, told } = await namesAhead;
                namesAhead = null;
                if (!isCurrentSearch()) return;
                const inHand = [].concat((annotation && annotation.clinvar) || []).map(block => String((block && block.variant_id) || ''));
                if (known && !inHand.includes(known.id)) return runLookup(null, forOtherName(known));
                if (known) LookupProgress.step('clinvarName', 'ok', `ClinVar knows this variant as "${typedName.name}"`);
                else otherNamesSettledNothing(known, told);
            }
            if (annotation && !geneHintGlobal) {
                const labelled = Array.from(getHitGenesUpper(annotation))[0];
                if (labelled) maneSelectForLabel(labelled);
            }
            const vepWanted = Boolean(annotation) && !codonOnlyResolutionGlobal && isGenomicVariant(gVariant);
            const vepAnswered = vepWanted
                ? fetchLookupVep(gVariant).then(() => true, () => new Promise(() => {}))
                : new Promise(() => {});
            // MyVariant files one indel under several ids, each holding part of
            // what it knows about it (see gatherAlleleRecords). Collect the rest
            // while the wait below runs.
            const siblingRecords = vepWanted ? gatherAlleleRecords(annotation, gVariant, lookupReference) : null;
            // (Not for a recoder whose answer was set aside: nothing is taken from it.)
            if (!recoderSetAside) {
                await Promise.race([
                    transcriptsPromise,
                    vepAnswered,
                    new Promise((resolve) => setTimeout(resolve, 6000))
                ]);
            }
            if (siblingRecords) {
                let gathered = null;
                try {
                    gathered = await settledWithin(siblingRecords, API_TIMEOUT_MS.siblingRecords, 'not checked in time');
                } catch (siblingErr) {
                    gathered = { status: 'unverified', detail: siblingErr.message };
                }
                if (!isCurrentSearch()) return;
                // (Also when nothing was added but the vcf block was re-anchored.)
                if (gathered.status === 'merged' || gathered.vcfRespelled) annotation = gathered.record;
                if (gathered.status === 'merged') {
                    LookupProgress.note('myvariant', `also filed under ${describeSiblingBlocks(gathered.added)}`);
                } else if (gathered.status === 'unverified') {
                    LookupProgress.note('myvariant', `its other ids for this allele were not checked — ${gathered.detail}`);
                }
            }
            // A newer search may have started while this one's annotation was in
            // flight; from here on every write hits shared UI (progress panel,
            // status line, cards), so a stale run must stop before it overwrites
            // the newer lookup's output.
            if (!isCurrentSearch()) return;
            // Bases the input states that GRCh37 does not hold there: the variant
            // as described does not exist on this assembly, and whatever was
            // resolved from its coordinates is about somewhere else.
            if (statedReferenceCheck) {
                await statedReferenceCheck;
                if (!isCurrentSearch()) return;
                refuseStatedReferenceMismatch();
            }
            assertResolvedVariantIdentity(query, gVariant, annotation);
            // A genomic input that came back spelled differently (ins → dup, a 3'
            // shift through a repeat) is only the same variant if it is the same
            // SEQUENCE. Spellings cannot answer that, so ask the reference — and
            // say so in the panel, because "I typed an insertion and got a
            // duplication" is exactly what a user needs reassurance about.
            if (genomicRespelling(query, gVariant)) {
                LookupProgress.step('identity', 'running');
                const alleleCheck = await checkResolvedAllele(gVariant);
                if (!isCurrentSearch()) return;
                if (alleleCheck.status === 'different') {
                    LookupProgress.step('identity', 'fail',
                        `${gVariant} is not the allele entered${alleleCheck.detail ? ` (${alleleCheck.detail})` : ''}`);
                    throw new Error('Variant identity mismatch: the resolved allele does not match the genomic input.');
                }
                if (alleleCheck.status === 'same') {
                    LookupProgress.step('identity', 'ok', `${gVariant} is the same allele as the input`);
                } else {
                    // Not proven either way. The recoder only ever offers
                    // candidates for the allele it was asked about, so carry on
                    // with its spelling — but do not claim a confirmation.
                    LookupProgress.step('identity', 'warn',
                        `not confirmed${alleleCheck.detail ? ` — ${alleleCheck.detail}` : ''}`);
                }
            }
            if (transcriptsFromRecoder.some(t => t.source === 'recoder')) {
                const recoderForQuery = lastRecoderResult.query === query ? lastRecoderResult.data : null;
                transcriptsFromRecoder = recoderTranscriptsForGenomic(recoderForQuery, gVariant, query);
            }
            const pairedAnnotationRows = buildCanonicalFromAnnotation(annotation, targetProtGlobal, query).transcriptsList;
            transcriptsFromRecoder = transcriptsFromRecoder.map(t => {
                const paired = pairedAnnotationRows.find(a => a.source === 'snpeff'
                    && a.transcript === t.transcript && a.cDNA === t.cDNA);
                return paired ? { ...t, protein: paired.protein, effect: paired.effect, gene: paired.gene } : t;
            });
            // A record re-keyed to ClinVar's allele kept only what ClinVar said, so
            // it has no transcript-specific protein rows of its own; VEP is asked
            // for them even when the recoder contributed none (it never answers a
            // gene-symbol BRCA1 query in time).
            //
            // And it is asked when the recoder contributed nothing at all — an rsID
            // takes Ensembl's recoder 5 to 50 s, longer than this page waits. The
            // record is then all there is, and MyVariant's own rows are the weaker
            // ones: none for a dbSNP-only record (rs80357906 came out "c.: N/A,
            // p.: N/A, Effect: delins"), snpEff's older transcript versions
            // otherwise. In that case the result is ready to show without VEP, so
            // VEP gets a deadline, counted from when it was asked.
            const unprompted = !transcriptsFromRecoder.length && !clinvarRekeyed;
            if (!codonOnlyResolutionGlobal && isGenomicVariant(gVariant)) {
                if (unprompted) LookupProgress.step('vep', 'running');
                try {
                    const vepRequest = fetchLookupVep(gVariant);
                    const waited = Date.now() - (vepStartedAt.get(gVariant) || Date.now());
                    const vep = unprompted
                        ? await settledWithin(vepRequest, Math.max(1000, API_TIMEOUT_MS.vepUnprompted - waited),
                            'Ensembl VEP did not answer in time')
                        : await vepRequest;
                    if (!isCurrentSearch()) return;
                    assertResolvedVariantIdentity(gVariant, vep.gVariant || gVariant, null);
                    const paired = transcriptsFromVep(vep.consequences, vep);
                    const intentGene = parseMyVariantQueryIntent(query).gene;
                    // A query that names a transcript has named its gene: VEP's row
                    // for that accession says which. That outranks a gene label on
                    // the annotation, which for overlapping genes can be the other
                    // one (ClinVar-derived EGFR exon 20 records say EGFR-AS1).
                    const namedAccession = /^(?:N[MR]_|ENST|LRG_)/i.test(intentGene) ? intentGene.replace(/\.\d+$/, '') : '';
                    const namedRow = namedAccession
                        ? paired.find(t => String(t.transcript).toUpperCase().replace(/\.\d+$/, '') === namedAccession)
                        : null;
                    // A gene given beside coordinates that is not one the allele
                    // lies in (see geneGivenBesideCoordinates): the allele's own
                    // gene takes its place, here and for everything after.
                    if (geneHintGlobal && isGenomicVariant(query)
                        && paired.length && !paired.some(t => t.gene.toUpperCase() === geneHintGlobal.toUpperCase())) {
                        const placed = await resolveGeneSymbolFromVep(vep.consequences, recoderData, vep.mostSevere);
                        if (!isCurrentSearch()) return;
                        // (NCBI was asked about the name when the lookup began, for
                        // the MANE label; its answer is waited for no longer than that is.)
                        let knownAs = null;
                        try {
                            const listed = await settledWithin(Promise.resolve().then(() => fetchClinicalTranscripts(geneHintGlobal)),
                                API_TIMEOUT_MS.maneLabel, 'NCBI did not say whose name that is in time');
                            knownAs = listed ? listed.knownAs : null;
                        } catch {
                            // Not known: said as a difference, not as another name.
                        }
                        if (!isCurrentSearch()) return;
                        const elsewhere = geneGivenBesideCoordinates(geneHintGlobal, paired.map(t => t.gene), placed, knownAs);
                        if (elsewhere) {
                            geneGivenElsewhere = elsewhere;
                            // An allele without a record has an annotation made up
                            // for it, whose only gene label is the name given.
                            const label = annotation && annotation.dbnsfp;
                            if (label && typeof label.genename === 'string' && Object.keys(label).length === 1
                                && label.genename.toUpperCase() === elsewhere.given.toUpperCase()) {
                                annotation.dbnsfp = { genename: elsewhere.gene };
                            }
                            geneHintGlobal = elsewhere.gene;
                            LookupProgress.note('parse', elsewhere.alias
                                ? `gene given as ${elsewhere.given}, another name for ${elsewhere.gene}`
                                : `gene given as ${elsewhere.given} — the allele lies in ${elsewhere.gene}, which is what is shown`);
                        }
                    }
                    const namedGene = geneHintGlobal || (namedRow && namedRow.gene)
                        || (/^(?:N[MRP]_|ENS|LRG_|CHR)/i.test(intentGene) ? '' : intentGene);
                    let relevant;
                    if (namedGene) {
                        relevant = paired.filter(t => t.gene.toUpperCase() === namedGene.toUpperCase());
                    } else {
                        // No gene was asked for. Keep the transcripts of the genes
                        // the record is labelled with — any of them, not the first
                        // label alone: MyVariant's ClinVar gene for m.8993T>G is
                        // MT-ATP8, a neighbour the variant is not in, and filtering
                        // on it discarded the MT-ATP6 row and with it the protein
                        // change. A label VEP places no transcript in is no reason
                        // to drop what VEP worked out from the allele itself.
                        const labelled = getHitGenesUpper(annotation);
                        relevant = paired.filter(t => labelled.has(t.gene.toUpperCase()));
                        if (!relevant.length) relevant = paired;
                    }
                    // VEP answers from Ensembl's own transcript set when its RefSeq
                    // one fails. Asked unprompted, that answer must not displace
                    // RefSeq rows the record already has: during an Ensembl blip
                    // "13 32906699 BRCA2 G GCA" came out on ENST00000544455.1
                    // while the record's NM_000059.3 row went unused. (Where
                    // RefSeq simply has no transcript, Ensembl's rows are the answer.)
                    const displacesRefSeq = unprompted && vep.refseqFailed && relevant.length > 0
                        && pairedAnnotationRows.some(a => /^N[MR]_/i.test(a.transcript));
                    if (relevant.length && !displacesRefSeq) transcriptsFromRecoder = relevant;
                    if (unprompted) {
                        if (displacesRefSeq) {
                            // ...and they are: rows the recoder brought while VEP was
                            // being waited for carry no protein change, and stayed —
                            // "p.: N/A · Effect: N/A" under this very sentence.
                            transcriptsFromRecoder = [];
                            LookupProgress.step('vep', 'warn', 'RefSeq transcripts unavailable — the record\'s own are shown');
                        } else {
                            LookupProgress.step('vep', relevant.length ? 'ok' : 'empty',
                                relevant.length ? `${relevant.length} transcript${relevant.length === 1 ? '' : 's'}` : 'no transcript here');
                        }
                    }
                } catch (err) {
                    // A lookup that has been overtaken has nothing to say here: the
                    // rows and the panel are the next lookup's by now.
                    if (!isCurrentSearch()) return;
                    // Keep nucleotide-only recoder rows when pairing is unavailable.
                    // An absent protein annotation is preferable to one from another transcript.
                    console.warn('Transcript-specific VEP annotation unavailable:', err);
                    if (unprompted) {
                        LookupProgress.step('vep', 'warn', describeUpstreamFailure(err));
                        // ...unless they only arrived while VEP was being waited for
                        // and the record has rows of its own: those say what the
                        // change does, which the recoder's do not, and they are
                        // what is shown when the recoder has not answered at all.
                        if (pairedAnnotationRows.length) transcriptsFromRecoder = [];
                    }
                }
                /*
                 * The protein names VEP gave on reverse-strand transcripts of an
                 * in-frame indel are its names for the left-aligned spelling, or
                 * are not shown (see reverseStrandRowsFrom) — whichever of its
                 * answers the rows came from: for this spelling, or for the NAME
                 * (the last-resort route, whose rows stay when it does not answer
                 * for the allele). Forward-strand rows are left as they are.
                 *
                 * (After the check above, not before it: an overtaken lookup
                 * whose VEP request failed went on to strip the protein names of
                 * the lookup that had replaced it — "BRAF V600E" came out
                 * "p.: N/A". Found in review.)
                 */
                if (inFrameIndel(gVariant) && transcriptsFromRecoder.some(row => row.source === 'vep' && row.strand === -1)) {
                    const spelling = await lookupVepSpelling(gVariant);
                    if (!isCurrentSearch()) return;
                    let leftAlignedRows = null;
                    if (spelling.checked) {
                        try {
                            // (With a deadline whoever asked: this answer only
                            // confirms names, and the result does not wait on it
                            // for as long as a request can stall.)
                            const request = fetchLookupVep(spelling.askedBy, { leftAlignedToo: false });
                            const waited = Date.now() - (vepStartedAt.get(spelling.askedBy) || Date.now());
                            const patience = unprompted ? API_TIMEOUT_MS.vepUnprompted : API_TIMEOUT_MS.vep;
                            const answer = await settledWithin(request, Math.max(1000, patience - waited),
                                'Ensembl VEP did not answer in time');
                            leftAlignedRows = transcriptsFromVep(answer.consequences, answer);
                        } catch (errLeftAligned) {
                            console.warn('VEP did not answer for the left-aligned spelling:', errLeftAligned);
                        }
                        if (!isCurrentSearch()) return;
                    }
                    const settled = reverseStrandRowsFrom(transcriptsFromRecoder, leftAlignedRows);
                    transcriptsFromRecoder = settled.rows;
                    // What the panel says of it. (The pairing has no line of its
                    // own there unless there is something to say.)
                    const remarks = [];
                    if (settled.replaced && spelling.askedBy !== gVariant) {
                        remarks.push({ text: `reverse-strand transcripts asked as ${spelling.askedBy} — the same allele, left-aligned: `
                            + 'Ensembl\'s protein name for an in-frame insertion or deletion there depends on where it is written' });
                    }
                    if (settled.withheld) {
                        remarks.push({ state: 'warn', text: 'protein change not shown: Ensembl names an in-frame insertion or deletion '
                            + 'on the reverse strand reliably only when it is written left-aligned, and no name could be had for it written that way' });
                    }
                    for (const remark of remarks) {
                        if (LookupProgress.stateOf('vep') === null) LookupProgress.step('vep', remark.state || 'ok', remark.text);
                        else LookupProgress.note('vep', remark.text, remark.state);
                    }
                }
                // Rows Ensembl's archive gave (see fetchVepHgvsHg19) are said to be its.
                if (transcriptsFromRecoder.some(row => row.source === 'vep' && row.archive)) {
                    const said = 'answered by Ensembl\'s GRCh37 archive (release 99) — the current service did not answer; transcript versions are the archive\'s';
                    if (LookupProgress.stateOf('vep') === null) LookupProgress.step('vep', 'warn', said);
                    else LookupProgress.note('vep', said, 'warn');
                }
            }
            if (!isCurrentSearch()) return;
            if (!transcriptsFromRecoder.length) {
                transcriptsFromRecoder = buildCanonicalFromAnnotation(annotation, targetProtGlobal, query).transcriptsList;
            }
            // These are the rows the result is built from; the waits that follow
            // (the MANE label, the cards) must not see them swapped underneath.
            transcriptRowsSettled = true;
            if (transcriptsFromRecoder.length && !codonOnlyResolutionGlobal) {
                const gene = geneHintGlobal || transcriptsFromRecoder.find(t => t.gene)?.gene
                    || Array.from(getHitGenesUpper(annotation))[0] || parseMyVariantQueryIntent(query).gene;
                let maneAccessions = [];
                try {
                    maneAccessions = await settledWithin(maneSelectForLabel(gene), API_TIMEOUT_MS.maneLabel, 'MANE lookup slow');
                } catch {
                    // Unlabelled is the honest outcome; the lookup is left to finish
                    // and is cached for the next variant in this gene.
                }
                transcriptsFromRecoder = markManeTranscripts(transcriptsFromRecoder, maneAccessions);
                if (!isCurrentSearch()) return;
                // A name ClinVar's own name for a variant settled is not thereby on
                // MANE Select: "CDKN2A c.3G>C" is ClinVar's name for a p14ARF variant
                // on NM_058195.4, and on NM_000077 it is p16's start codon. Where
                // the two differ the card says which was read, and offers the other.
                if (nameSettledByClinvar && nameSettledByClinvar.accession && !nameReadOn) {
                    const bare = accession => String(accession || '').replace(/\.\d+$/, '');
                    let clinical = null;
                    try {
                        clinical = await settledWithin(fetchClinicalTranscripts(nameSettledByClinvar.gene), API_TIMEOUT_MS.nameNote, 'slow');
                    } catch {
                        // Not known in time: the Transcript line still says where it was read.
                    }
                    if (!isCurrentSearch()) return;
                    const maneSelect = (clinical && clinical.select) || maneAccessions.find(a => /^NM_\d+\.\d+$/.test(a)) || '';
                    const select = maneSelect || (clinical && clinical.refseqSelect) || '';
                    const selectLabel = maneSelect ? 'MANE Select' : 'RefSeq Select';
                    // The gene's other clinical transcripts on which another record
                    // carries this very name (see settledNameAlternatives) — and
                    // MANE Select, where ClinVar's name is on another transcript.
                    const alternatives = select
                        ? settledNameAlternatives(nameSearchHits, nameSettledByClinvar, select, clinical ? clinical.plusClinical : [])
                        : [];
                    if (alternatives.length) {
                        const onSelect = bare(select) === bare(nameSettledByClinvar.accession);
                        const plus = Boolean(clinical && clinical.plusClinical.some(a => bare(a) === bare(nameSettledByClinvar.accession)));
                        nameReadOn = {
                            ...nameSettledByClinvar,
                            basis: onSelect ? `the ${selectLabel} transcript of ${nameSettledByClinvar.gene}`
                                : `the transcript ClinVar names this variant on${plus ? ` (a MANE Plus Clinical transcript of ${nameSettledByClinvar.gene})` : ''}`,
                            select,
                            selectLabel,
                            alternatives,
                            untried: [],
                            rejected: []
                        };
                    }
                }
            }
            // Display annotation
            statusEl.textContent = 'Annotation retrieved';
            // Show what the input actually resolved to. Users paste a coordinate row
            // and get back a page of cards; without this they cannot tell which
            // transcript, which HGVS form, or even which build the tool settled on.
            {
                const canonical = Array.isArray(transcriptsFromRecoder) && transcriptsFromRecoder.length
                    ? transcriptsFromRecoder[selectTranscriptForQuery(transcriptsFromRecoder, query)]
                    : null;
                const summaryForPanel = buildSummary(annotation, gVariant);
                const rowValue = (name) => {
                    const row = summaryForPanel.find((r) => r.name === name);
                    return row ? String(row.value) : '';
                };
                LookupProgress.resolved({
                    input: rawInput,
                    genomic: isGenomicVariant(gVariant) ? gVariant : '',
                    cdna: canonical && canonical.cDNA ? `${canonical.transcript}:${canonical.cDNA}` : '',
                    protein: canonical && canonical.protein ? canonical.protein : '',
                    // The summary's gene row can repeat a symbol once per transcript
                    // ("BRAF, BRAF,BRAF"); the panel wants it named once.
                    gene: dedupeSymbolList(rowValue('Gene(s)')) || geneHintGlobal || '',
                    consequence: canonical ? transcriptEffect(canonical) : rowValue('Consequence'),
                    assembly: 'GRCh37/hg19'
                });
                // The recoder may still be working (it takes Ensembl up to a minute
                // over an rsID); say that nothing was lost by not waiting. (Grey,
                // not amber: left alone, finish() would mark it as a warning.)
                if (LookupProgress.stateOf('recoder') === 'running') {
                    LookupProgress.step('recoder', 'empty', 'still answering — not needed: the variant was resolved without it');
                }
                LookupProgress.finish('ok', 'Variant resolved');
                // The panel header now carries the outcome, so the legacy status
                // line below it would just repeat "Annotation retrieved".
                statusEl.textContent = '';
            }
            summaryTable.innerHTML = '';
            const summaryRows = buildSummary(annotation, gVariant);
            summaryRows.forEach(row => {
                const tr = document.createElement('tr');
                const th = document.createElement('th');
                th.textContent = row.name;
                const td = document.createElement('td');
                td.textContent = String(row.value);
                tr.appendChild(th);
                tr.appendChild(td);
                summaryTable.appendChild(tr);
            });
            // Build detailed sections
            let detailsData = buildDetailsData(annotation, rawInput, gVariant);
            const detailsContainer = document.getElementById('detailsContainer');
            const aiReviewExtras = {};
            const evidenceRequests = new Map();
            let clinvarVariantId = '';
            const getClinvarRecord = () => clinvarVariantId
                ? reuseLookupRequest(evidenceRequests, `clinvar:${clinvarVariantId}`, () => fetchClinvarVariant(clinvarVariantId))
                : Promise.resolve(null);
            const loadPubmedSearch = (term, limit, variantQuery) => {
                const key = JSON.stringify([term, limit, variantQuery?.gene, variantQuery?.variant, variantQuery?.extra]);
                return reuseLookupRequest(evidenceRequests, key, () => fetchPubmedArticles(term, limit, variantQuery));
            };
            // Card results reused by the AI-review buildContext but NOT spread into
            // supplemental_card_data (they already appear top-level in the payload,
            // so keeping them out of aiReviewExtras avoids sending two copies).
            const cardDataCache = {};

            // GRCh37 VCF-style alleles for this lookup, resolved once and shared by
            // every allele-dependent consumer (gnomAD v2 link, gnomAD v4 API, SpliceAI,
            // AI review context). For indels whose HGVS notation carries no alleles
            // this reads the reference sequence, so the promise is memoised here rather
            // than re-derived per card.
            let vcfAllelesPromise = null;
            const getResolvedVcfAlleles = () => {
                if (!vcfAllelesPromise) {
                    vcfAllelesPromise = resolveVcfAlleles(rawInput, gVariant, annotation, lookupReference).catch(() => null);
                }
                return vcfAllelesPromise;
            };

            // Attempt to fetch extended COSMIC data from a custom API if configured.
            const COSMIC_ENDPOINT = window.COSMIC_API_ENDPOINT || null;
            const COSMIC_META_URL = window.COSMIC_META_URL || null;
            // A codon-region pseudo-variant is not an hgvsg COSMIC can match.
            if (COSMIC_ENDPOINT && !codonOnlyResolutionGlobal) {
                try {
                    const cosmicPromise = fetchWithTimeout(`${COSMIC_ENDPOINT}?hgvsg=${encodeURIComponent(gVariant)}`, {}, API_TIMEOUT_MS.cosmic);
                    const metaPromise = COSMIC_META_URL
                        ? fetchWithTimeout(COSMIC_META_URL, {}, API_TIMEOUT_MS.cosmicMeta)
                        : Promise.resolve(null);
                    const [cosmicResult, metaResult] = await Promise.allSettled([cosmicPromise, metaPromise]);
                    if (cosmicResult.status === 'fulfilled' && cosmicResult.value.ok) {
                        const cosmicData = await cosmicResult.value.json();
                        // Optionally load cosmic meta to compute frequencies
                        let meta = null;
                        if (metaResult.status === 'fulfilled' && metaResult.value && metaResult.value.ok) {
                            meta = await metaResult.value.json();
                        }
                        const cosmicItems = {};
                        // Basic COSMIC metrics
                        cosmicItems['Total Tumors'] = cosmicData.COSMIC_COUNT;
                        if (cosmicData.COSMIC_PROTEIN) cosmicItems['Protein Change'] = cosmicData.COSMIC_PROTEIN;
                        if (cosmicData.COSMIC_EFFECT) cosmicItems['Effect'] = cosmicData.COSMIC_EFFECT;
                        // Compute frequencies if meta is available
                        let geneNameForDisplay = cosmicData.COSMIC_GENE || 'gene';
                        if (meta) {
                            const totalTumors = meta.total_samples_overall || 1;
                            const geneTumors = cosmicData.COSMIC_SAMPLES_WITH_GENE || 1;
                            const freqOverall = ((cosmicData.COSMIC_COUNT / totalTumors) * 100).toFixed(4);
                            const freqGene = ((cosmicData.COSMIC_COUNT / geneTumors) * 100).toFixed(2);
                            cosmicItems['Frequency (overall)'] = `${freqOverall}% of all tumors`;
                            cosmicItems[`Frequency in ${geneNameForDisplay}`] = `${freqGene}% of tumors with ${geneNameForDisplay} mutations`;
                        }
                        // Gene link to COSMIC analysis page if gene symbol is available
                        if (cosmicData.COSMIC_GENE) {
                            const encodedGene = encodeURIComponent(cosmicData.COSMIC_GENE);
                            const geneLink = `https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=${encodedGene}`;
                            cosmicItems['COSMIC Gene Page'] = { html: `<a href="${geneLink}" target="_blank" rel="noopener noreferrer">View analysis for ${escapeHtml(cosmicData.COSMIC_GENE)}</a>` };
                        }
                        // Site counts with per-type frequencies and gene-specific frequencies
                        if (cosmicData.COSMIC_SITE_COUNTS) {
                            const siteRows = [];
                            for (const [type, info] of Object.entries(cosmicData.COSMIC_SITE_COUNTS)) {
                                const count = info.count || 0;
                                const samplesWithGeneType = info.samples_with_gene_in_type || 1;
                                let rowText = `${escapeHtml(type)}: ${count} tumor${count === 1 ? '' : 's'}`;
                                if (meta && meta.total_samples_by_cancer_type && meta.total_samples_by_cancer_type[type]) {
                                    const typeTotal = meta.total_samples_by_cancer_type[type] || 1;
                                    const typeFreq = ((count / typeTotal) * 100).toFixed(2);
                                    const geneFreqType = ((count / samplesWithGeneType) * 100).toFixed(2);
                                    rowText += ` (${typeFreq}% of ${escapeHtml(type)}, ${geneFreqType}% with ${escapeHtml(geneNameForDisplay)})`;
                                }
                                siteRows.push(`<li>${rowText}</li>`);
                            }
                            cosmicItems['Site Counts'] = { html: `<ul>${siteRows.join('')}</ul>` };
                        }
                        if (meta && meta.last_updated) {
                            cosmicItems['Dataset Last Updated'] = meta.last_updated;
                        }
                        // Pre-computed frequencies and site breakdown are kept in
                        // details["COSMIC (Extended)"]; the raw counts + meta totals
                        // that produced them are omitted from the AI payload to avoid
                        // duplicating COSMIC data three ways.
                        detailsData.push({ title: 'COSMIC (Extended)', items: cosmicItems });
                    }
                } catch (cosmicErr) {
                    console.warn('COSMIC API error', cosmicErr);
                }
            }

            // Render details
            detailsContainer.innerHTML = '';
            detailsData.forEach(cat => {
                const detailsEl = document.createElement('details');
                const summaryEl = document.createElement('summary');
                summaryEl.textContent = cat.title;
                detailsEl.appendChild(summaryEl);
                const table = document.createElement('table');
                Object.keys(cat.items).forEach(key => {
                    const tr = document.createElement('tr');
                    const th = document.createElement('th');
                    th.textContent = key;
                    const td = document.createElement('td');
                    const value = cat.items[key];
                    if (value && typeof value === 'object' && Object.prototype.hasOwnProperty.call(value, 'html')) {
                        td.innerHTML = value.html;
                    } else {
                        td.textContent = String(value);
                    }
                    tr.appendChild(th);
                    tr.appendChild(td);
                    table.appendChild(tr);
                });
                detailsEl.appendChild(table);
                detailsContainer.appendChild(detailsEl);
            });
            // (Its gnomAD link is built from the row as typed; a row that was not
            // left-aligned gets the page gnomAD has, as the card's link does.)
            getResolvedVcfAlleles().then((alleles) => {
                if (!alleles || !alleles.asTyped || !isCurrentSearch()) return;
                const upgraded = buildGnomadVariantUrl(rawInput, gVariant, annotation && annotation._id, annotation && annotation.vcf, alleles);
                for (const link of detailsContainer.querySelectorAll('a')) {
                    if (upgraded && /gnomad\.broadinstitute\.org\/variant\//.test(link.getAttribute('href') || '')) link.setAttribute('href', upgraded);
                }
            });

            // Build and display cards summarising key annotations. Bail if a newer
            // search started while this one's annotation was being fetched — otherwise
            // this stale run would clear and rebuild over the newer results.
            if (!isCurrentSearch()) return;
            const cardsContainer = document.getElementById('cardsContainer');
            cardsContainer.innerHTML = '';
            // Helper to extract field from summaryRows
            const getSummaryValue = (name) => {
                const r = summaryRows.find(row => row.name === name);
                return r ? String(r.value) : '';
            };
            // Extract gene(s), cDNA and protein
            let geneNames = getSummaryValue('Gene(s)');
            // Deduplicate gene names to avoid repeated display when multiple transcripts contribute the same gene.
            if (geneNames) {
                const uniq = Array.from(new Set(geneNames.split(',').map(g => g.trim()).filter(Boolean)));
                geneNames = uniq.join(', ');
            }
            const transcriptDisplay = transcriptsFromRecoder?.length
                ? buildTranscriptDisplay(transcriptsFromRecoder, query)
                : buildCanonicalFromAnnotation(annotation, targetProtGlobal, query);
            const { transcriptsList, cDNAHTML } = transcriptDisplay;
            const protein = transcriptDisplay.canonicalProtein;
            const selectedTranscript = transcriptDisplay.selected;
            const effect = selectedTranscript
                ? transcriptEffect(selectedTranscript)
                : getSummaryValue('Consequence') || getSummaryValue('Variant Type');
            const mapGene = selectedTranscript?.gene || geneNames.split(',')
                .map(gene => gene.trim()).find(gene => gene && !isChromosomeLikeGeneSymbol(gene)) || geneHintGlobal;
            const mapPosition = nameShared ? null : parseGenomicHgvs(gVariant);
            void showGeneMap(geneMap, {
                gene: mapGene, assembly: 'GRCh37', selected: selectedTranscript?.transcript,
                genomic: mapPosition, unresolved: !mapPosition,
                markerLabel: codonOnlyResolutionGlobal ? 'Codon region' : mapPosition?.type === 'region' ? 'Queried region' : 'Variant'
            }, isCurrentSearch);
            // Card: Variant info
            {
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'Variant';
                applyCardTheme(card, 'Variant');
                card.appendChild(title);
                const content = document.createElement('div');
                content.className = 'card-content';
                const makeLine = (label, value) => {
                    const span = document.createElement('span');
                    span.innerHTML = `<strong>${escapeHtml(label)}:</strong> ${value ? escapeHtml(value) : 'N/A'}`;
                    return span;
                };
                // Several ClinVar variants have the protein change that was typed
                // and it is the name of none of them. Which one is shown (if
                // any) was not the user's choice, so they are all offered.
                const sharedProteinChangeNote = () => {
                    if (!nameShared || !typedName) return null;
                    const note = document.createElement('span');
                    note.className = 'protein-change-shared-note';
                    note.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                    // (All of them, whatever is shown: which of them a record on the
                    // page is, is not always knowable — it may carry no ClinVar id.)
                    const others = nameShared.variants;
                    const all = `${nameShared.variants.length} ${typedName.gene} variants in ClinVar `
                        + (nameShared.how === 'several' ? `go by "${typedName.name}"` : `have the protein change "${typedName.name}"`);
                    note.appendChild(document.createTextNode(`${all}, and the name does not say which: `));
                    others.slice(0, 6).forEach((variant, i) => {
                        if (i) note.appendChild(document.createTextNode(', '));
                        const link = document.createElement('a');
                        link.setAttribute('href', `?variant=${encodeURIComponent(variant.hgvs)}`);
                        link.textContent = variant.hgvs;
                        note.appendChild(link);
                    });
                    note.appendChild(document.createTextNode(others.length > 6 ? ', …' : '.'));
                    return note;
                };
                // X has two meanings; the one taken is said, with the other.
                const stopReadingNote = () => {
                    const stop = (query.match(/p\.[A-Za-z]{3}\d+Ter$/) || [])[0] || '';
                    const xNote = document.createElement('span');
                    xNote.className = 'protein-name-note';
                    xNote.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                    xNote.appendChild(document.createTextNode(`"X" was read as a stop codon${stop ? ` (${stop})` : ''}.`));
                    if (typedName && stop) {
                        const any = `${typedName.gene} ${stop.replace(/Ter$/, 'Xaa')}`;
                        xNote.appendChild(document.createTextNode(' If it stands for any amino acid, look up '));
                        const link = document.createElement('a');
                        link.setAttribute('href', `?variant=${encodeURIComponent(any)}`);
                        link.textContent = any;
                        xNote.appendChild(link);
                        xNote.appendChild(document.createTextNode('.'));
                    }
                    return xNote;
                };
                if (codonOnlyResolutionGlobal) {
                    // Not a variant coordinate — the span of the affected codon(s).
                    content.appendChild(makeLine('Codon region (hg19)', gVariant));
                    // Why only the codon, where the name could have been an allele.
                    const open = codonOnlyResolutionGlobal.open;
                    if (open) {
                        const why = document.createElement('span');
                        why.className = 'protein-name-note';
                        why.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                        const residue = (open.stop || codonOnlyResolutionGlobal.proteinChange).replace(/^p\./, '').replace(/(?:Ter|Xaa)$/, '');
                        if (open.reading === 'any-residue') {
                            why.textContent = `"X" was read as any amino acid (${codonOnlyResolutionGlobal.proteinChange}), not as a stop: `
                                + `no single-base change turns ${residue} into a stop codon`
                                + (open.recordsKnown ? ', and no such variant is on record.' : '.');
                        } else if (open.reading === 'no-single-base') {
                            why.textContent = `No single-base change gives ${codonOnlyResolutionGlobal.proteinChange}, and which larger `
                                + 'changes do could not be looked up, so only the codon is shown.';
                        } else if (open.reading === 'x-unsettled') {
                            // Ensembl did not say which change a stop here would be.
                            // Nothing is claimed about records: MyVariant's name search
                            // finds none for "KRAS p.Gln61Ter", and holds the variant.
                            why.textContent = `"X" can mean a stop codon or any amino acid. Which nucleotide change a stop here `
                                + `(${open.stop}) would be could not be looked up, so only the codon is shown, as any amino acid `
                                + `(${codonOnlyResolutionGlobal.proteinChange}).`;
                        } else {
                            // (A 404 says "no record"; an outage says nothing.)
                            why.appendChild(document.createTextNode(
                                `${typedX ? '"X" was read as a stop codon. ' : ''}`
                                + `${codonOnlyResolutionGlobal.proteinChange} can be any of ${open.alleles.length} nucleotide changes`
                                + (open.recordsKnown === false
                                    ? '. MyVariant could not be asked which of them is on record, so no single one is shown: '
                                    : ' and none of them is on record, so no single one is shown: ')));
                            open.alleles.slice(0, 4).forEach((id, i) => {
                                if (i) why.appendChild(document.createTextNode(', '));
                                const link = document.createElement('a');
                                link.setAttribute('href', `?variant=${encodeURIComponent(id)}`);
                                link.textContent = id;
                                why.appendChild(link);
                            });
                            why.appendChild(document.createTextNode(open.alleles.length > 4 ? ', …' : '.'));
                        }
                        content.appendChild(why);
                    }
                    const sharedInCodon = sharedProteinChangeNote();
                    // (ClinVar knowing variants by the stop's name is what made "X" a stop here.)
                    if (sharedInCodon && typedX && !open) content.appendChild(stopReadingNote());
                    if (sharedInCodon) content.appendChild(sharedInCodon);
                    const codonNote = document.createElement('span');
                    codonNote.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                    codonNote.textContent = `Resolved to residue ${codonOnlyResolutionGlobal.residueStart}`
                        + (codonOnlyResolutionGlobal.residueEnd !== codonOnlyResolutionGlobal.residueStart
                            ? `–${codonOnlyResolutionGlobal.residueEnd}` : '')
                        + `${codonOnlyResolutionGlobal.transcript ? ` on ${codonOnlyResolutionGlobal.transcript}` : ''} only. Protein notation does not determine the`
                        + ' nucleotide change, so allele-based results (gnomAD, SpliceAI, an exact ClinVar record)'
                        + ' are unavailable — enter the c. or g. notation for those.'
                        + (codonOnlyResolutionGlobal.placedBases
                            ? ` The region is ${codonOnlyResolutionGlobal.placedBases === 1 ? 'the one base' : `the ${codonOnlyResolutionGlobal.placedBases} bases`}`
                                + ' of the codon that MyVariant\'s records place: Ensembl, which maps the whole codon, did not answer.'
                            : '');
                    content.appendChild(codonNote);
                } else {
                    content.appendChild(makeLine('g.', gVariant));
                    if (typedX) content.appendChild(stopReadingNote());
                    const sharedNote = sharedProteinChangeNote();
                    if (sharedNote) content.appendChild(sharedNote);
                    if (allelesOnRecord && (allelesOnRecord.others.length || (allelesOnRecord.unasked || []).length)) {
                        // A protein change does not say which allele; MyVariant holds
                        // several. Which one is shown is a choice made for the user.
                        const { others, tied, unasked = [] } = allelesOnRecord;
                        const typed = (query.match(/p\.[^\s:]+/i) || [])[0] || 'This protein change';
                        const alleleNote = document.createElement('span');
                        alleleNote.className = 'protein-alleles-note';
                        alleleNote.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                        const listAlleles = (ids) => {
                            ids.slice(0, 4).forEach((id, i) => {
                                if (i) alleleNote.appendChild(document.createTextNode(', '));
                                const link = document.createElement('a');
                                link.setAttribute('href', `?variant=${encodeURIComponent(id)}`);
                                link.textContent = id;
                                alleleNote.appendChild(link);
                            });
                            alleleNote.appendChild(document.createTextNode(ids.length > 4 ? ', …' : '.'));
                        };
                        if (others.length) {
                            alleleNote.appendChild(document.createTextNode(`${typed} is ${others.length + 1} alleles on record. `
                                + (tied ? 'Nothing tells them apart; this is one of them, ' : 'This is the best documented one; ')
                                + `the other${others.length === 1 ? ' is' : 's are'} `));
                            listAlleles(others);
                        }
                        // (Alleles MyVariant could not be asked about: one of them
                        // may be on record too, and better documented.)
                        if (unasked.length) {
                            alleleNote.appendChild(document.createTextNode(others.length
                                ? ` MyVariant could not be asked about ${unasked.length === 1 ? 'a further one' : 'further ones'}: `
                                : `${typed} can be ${unasked.length + 1} nucleotide changes. This one is on record; MyVariant could not be asked about `
                                    + `the other${unasked.length === 1 ? '' : 's'}, which may be better documented: `));
                            listAlleles(unasked);
                        }
                        content.appendChild(alleleNote);
                    }
                    if (rsidAlleles.length > 1) {
                        // An rsID with several alleles does not say which one is
                        // meant. The best documented one is shown; that is a choice
                        // made for the user, so it is stated, with the others.
                        const others = rsidAlleles.slice(1);
                        const rsNote = document.createElement('span');
                        rsNote.className = 'rsid-alleles-note';
                        rsNote.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                        rsNote.appendChild(document.createTextNode(
                            `${query} names ${rsidAlleles.length} alleles. This is the best documented one; the other${others.length === 1 ? ' is' : 's are'} `));
                        others.forEach((id, i) => {
                            if (i) rsNote.appendChild(document.createTextNode(', '));
                            const link = document.createElement('a');
                            link.setAttribute('href', `?variant=${encodeURIComponent(id)}`);
                            link.textContent = id;
                            rsNote.appendChild(link);
                        });
                        rsNote.appendChild(document.createTextNode('.'));
                        content.appendChild(rsNote);
                    }
                    // Which transcript a gene-symbol name was read on, when there was
                    // more than one it could have been (see nameReadingNote).
                    // Only readings that are another variant are offered; a name that
                    // is this variant on each of them needs nothing said at all.
                    const otherReadings = nameReadOn ? namesakesGivenRows(nameReadOn, transcriptsFromRecoder,
                        { onRecord: [].concat((annotation && annotation.clinvar) || []).some(block => block && block.variant_id) }) : [];
                    const sameOnEach = Boolean(nameReadOn) && (nameReadOn.alternatives || []).length > 0
                        && !otherReadings.length && !(nameReadOn.rejected || []).length;
                    const readingNote = sameOnEach ? null : nameReadingNote(nameReadOn && { ...nameReadOn, alternatives: otherReadings });
                    if (readingNote) {
                        const note = document.createElement('span');
                        note.className = 'name-reading-note';
                        note.style.cssText = 'font-size:0.78rem;color:#1e3a8a;background:#dbeafe;padding:3px 6px;border-radius:4px;';
                        note.appendChild(document.createTextNode(readingNote.text));
                        for (const other of readingNote.links) {
                            note.appendChild(document.createTextNode(` ${other.lead} `));
                            const link = document.createElement('a');
                            link.setAttribute('href', `?variant=${encodeURIComponent(other.variant)}`);
                            link.textContent = other.variant;
                            note.appendChild(link);
                            note.appendChild(document.createTextNode('.'));
                        }
                        content.appendChild(note);
                    }
                    if (renamed) {
                        // The name typed is not on the page anywhere else: say what
                        // it was taken to mean, and on whose authority.
                        const nameNote = document.createElement('span');
                        nameNote.className = 'other-name-note';
                        nameNote.style.cssText = 'font-size:0.78rem;color:#1e3a8a;background:#dbeafe;padding:3px 6px;border-radius:4px;';
                        nameNote.textContent = otherNameNote(renamed, true);
                        content.appendChild(nameNote);
                    }
                }
                // VCF-style CHROM-POS-REF-ALT (GRCh37) — the form gnomAD, SpliceAI and
                // most VCF-derived tools index by, and the one to paste into them.
                // Resolved asynchronously because an indel's alleles are read off the
                // reference; rendered as a placeholder so the line keeps its position.
                const vcfLine = document.createElement('span');
                vcfLine.innerHTML = '<strong>VCF (hg19):</strong> <span style="color:#9ca3af;">resolving…</span>';
                content.appendChild(vcfLine);
                getResolvedVcfAlleles().then((alleles) => {
                    if (!alleles || !alleles.ref || !alleles.alt) {
                        vcfLine.innerHTML = '<strong>VCF (hg19):</strong> N/A';
                        return;
                    }
                    const vcfId = `${alleles.chrom}-${alleles.pos}-${alleles.ref}-${alleles.alt}`;
                    vcfLine.innerHTML = `<strong>VCF (hg19):</strong> ${escapeHtml(vcfId)}`;
                    // Only flag the shift when the position actually moved — otherwise the
                    // caveat reads as a warning about a variant that has nothing to warn about.
                    const gStart = parseGenomicHgvs(gVariant)?.start;
                    if (alleles.source === 'reference' && (alleles.asTyped || (gStart !== undefined && Number(alleles.pos) !== gStart))) {
                        // Explain the coordinate mismatch a reader would otherwise take
                        // for a bug: HGVS shifts indels 3′, VCF left-aligns them.
                        vcfLine.title = 'Left-aligned against the GRCh37 reference. HGVS places an indel at its 3′-most position while VCF (and gnomAD) use the 5′-most one, so this position can differ from the g. notation above.'
                            // A row that was not left-aligned is not shown as pasted.
                            + (alleles.asTyped ? ` The row as entered: ${alleles.asTyped}.` : '');
                        const note = document.createElement('span');
                        note.style.cssText = 'font-size:0.75rem;color:#6b7280;';
                        note.textContent = '(left-aligned)';
                        vcfLine.appendChild(document.createTextNode(' '));
                        vcfLine.appendChild(note);
                    }
                });
                content.appendChild(makeLine('Gene', geneNames));
                if (geneGivenElsewhere) {
                    // The gene shown is not the one that was given with the
                    // coordinates: say so, and whether it is the same gene.
                    const { given, gene, alias } = geneGivenElsewhere;
                    const geneNote = document.createElement('span');
                    geneNote.className = 'gene-given-note';
                    geneNote.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                    geneNote.textContent = alias
                        ? `Given as ${given}, which is another name for ${gene}.`
                        : `The gene given with these coordinates is ${given}, but the allele lies in ${gene} (Ensembl), which is what is shown. Check the row.`;
                    content.appendChild(geneNote);
                }
                // All summary fields refer to this one transcript. A missing
                // protein consequence must not be borrowed from another isoform.
                const canonicalCVal = selectedTranscript?.cDNA || '';
                const canonicalProtVal = selectedTranscript?.protein || '';
                if (selectedTranscript?.transcript) {
                    content.appendChild(makeLine('Transcript', selectedTranscript.transcript
                        + (selectedTranscript.maneSelect ? ' (MANE Select)' : '')));
                }
                if (selectedTranscript?.archive) {
                    // The names below are the archive's (see fetchVepHgvsHg19):
                    // right for the allele, on the transcripts of 2020.
                    const archiveNote = document.createElement('span');
                    archiveNote.className = 'archive-transcript-note';
                    archiveNote.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                    archiveNote.textContent = ensemblArchiveNote(selectedTranscript);
                    content.appendChild(archiveNote);
                }
                content.appendChild(makeLine('c.', canonicalCVal));
                // What was typed has to be what is shown. A substitution has one
                // spelling, so a typed "c.512T>G" that is on none of the
                // transcripts listed means the name was read on some other one
                // (Ensembl, left to pick, resolved "PTEN:c.512T>G" to a variant
                // that is c.1026+59T>G on every RefSeq transcript of PTEN).
                const typedCoding = codingSubstitutionNotShown(query, targetCdnaGlobal, transcriptsList);
                if (typedCoding) {
                    const mismatch = document.createElement('span');
                    mismatch.className = 'coding-name-note';
                    mismatch.style.cssText = 'font-size:0.78rem;color:#92400e;background:#fef3c7;padding:3px 6px;border-radius:4px;';
                    mismatch.textContent = `${typedCoding} was entered, but this variant is ${typedCoding} on none of the transcripts `
                        + 'shown here: the name was read on a different transcript. Check that this is the variant you mean, '
                        + 'or enter it with its transcript (NM_…:c.…).';
                    content.appendChild(mismatch);
                }
                content.appendChild(makeLine('p.', formatProteinDisplayWithSingleLetter(canonicalProtVal)));
                content.appendChild(makeLine('Effect', effect));
                const ucscUrl = buildUcscHg19Url(rawInput, gVariant, annotation);
                if (ucscUrl) {
                    // Build with DOM nodes rather than makeLine (which escapes its value) so the
                    // link renders as a real anchor.
                    const ucscSpan = document.createElement('span');
                    const ucscLabel = document.createElement('strong');
                    ucscLabel.textContent = 'UCSC (hg19):';
                    ucscSpan.appendChild(ucscLabel);
                    ucscSpan.appendChild(document.createTextNode(' '));
                    const ucscLink = document.createElement('a');
                    ucscLink.href = ucscUrl;
                    ucscLink.target = '_blank';
                    ucscLink.rel = 'noopener noreferrer';
                    ucscLink.textContent = 'Zoom to region';
                    ucscSpan.appendChild(ucscLink);
                    content.appendChild(ucscSpan);
                }
                // Append list of transcripts showing cDNA and protein for each transcript in a collapsible details element
                if (transcriptsList && transcriptsList.length > 1) {
                    const detailsEl = document.createElement('details');
                    const summaryEl = document.createElement('summary');
                    summaryEl.textContent = 'Other transcripts';
                    detailsEl.appendChild(summaryEl);
                    const ul = document.createElement('ul');
                    ul.style.marginTop = '0.25em';
                    ul.style.paddingLeft = '1.2em';
                    transcriptsList.forEach((t) => {
                        const li = document.createElement('li');
                        // dbNSFP entries have no transcript accession — render just the
                        // cDNA rather than a dangling ": c.1799T>A".
                        let inner = [t.transcript, t.cDNA].filter(Boolean).join(': ');
                        if (t.protein) inner += `, ${t.proteinAccession ? t.proteinAccession + ':' : ''}${t.protein}`;
                        if (transcriptEffect(t)) inner += ` — ${transcriptEffect(t)}`;
                        if (t.canonical) {
                            li.innerHTML = `<strong>${escapeHtml(inner)}</strong>`;
                        } else {
                            li.textContent = inner;
                        }
                        ul.appendChild(li);
                    });
                    detailsEl.appendChild(ul);
                    content.appendChild(detailsEl);
                }
                card.appendChild(content);
                cardsContainer.appendChild(card);
            }
            // Card: ClinVar
            {
                // Build a more comprehensive ClinVar card using data from annotation.clinvar
                const clin = annotation.clinvar;
                // Determine the default ClinVar link: use variant_id when available, otherwise build a search link.
                let clinVarLink = '';
                let variantId = '';
                if (clin && clin.variant_id) {
                    variantId = String(clin.variant_id);
                    // numeric variant_id corresponds to a ClinVar Variation page
                    if (/^\d+$/.test(variantId)) {
                        clinVarLink = `https://www.ncbi.nlm.nih.gov/clinvar/variation/${variantId}/`;
                    } else {
                        clinVarLink = `https://www.ncbi.nlm.nih.gov/clinvar/${variantId}`;
                    }
                } else {
                    // Build a search term using gene and protein when variant_id is unavailable
                    let searchTerm = '';
                    const firstGene = geneNames ? geneNames.split(',')[0].trim() : '';
                    const protSingle = proteinSearchTerm(targetProtGlobal) || proteinSearchTerm(protein);
                    if (firstGene) {
                        searchTerm = firstGene;
                        if (protSingle) searchTerm += ` ${protSingle}`;
                    }
                    if (!searchTerm) searchTerm = gVariant;
                    clinVarLink = `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(searchTerm)}`;
                }
                // Summarize significance categories and conditions from RCV entries
                let sigSummary = [];
                let conditionsList = [];
                let rcvDetails = [];
                if (clin && clin.rcv) {
                    const rcvArr = Array.isArray(clin.rcv) ? clin.rcv : [clin.rcv];
                    const sigCount = {};
                    const condSet = new Set();
                    rcvArr.forEach(rc => {
                        let cs = rc.clinical_significance;
                        let sigStr = null;
                        if (cs) {
                            if (typeof cs === 'object' && cs.description) sigStr = cs.description;
                            else sigStr = cs;
                            if (sigStr) {
                                sigCount[sigStr] = (sigCount[sigStr] || 0) + 1;
                            }
                        }
                        if (rc.conditions && rc.conditions.name) {
                            condSet.add(rc.conditions.name);
                        }
                        // Collect details per accession for optional details view
                        const acc = rc.accession || '';
                        const condName = rc.conditions?.name || '';
                        const review = rc.review_status || '';
                        rcvDetails.push({ accession: acc, significance: sigStr || 'N/A', condition: condName, review });
                    });
                    sigSummary = Object.entries(sigCount).map(([k, v]) => `${k} (${v})`);
                    conditionsList = Array.from(condSet);
                }
                // Fallback recovery from the live ClinVar region query.
                //
                // MyVariant.info sometimes carries no `clinvar` block for the queried
                // variant even though ClinVar itself has an entry (its mirror lags live
                // ClinVar, particularly for newer somatic records). When that happens
                // there is no variant_id, so significance renders as "N/A" and the
                // per-variant VCV lookup below is skipped — yet the same variant shows
                // up in the region pull. Recover the ClinVar variation ID by matching the
                // region results to the queried variant on exact position + alleles, so
                // the significance line, somatic/oncogenicity data and variation link all
                // populate as they would for a MyVariant-indexed variant.
                let prefetchedNearby = null;       // reused by the nearby-variants plot and the same-protein section
                let recoveredSignificance = '';    // germline classification recovered from the region pull
                let recoveredFromRegion = false;
                {
                    const recoveryTuple = buildVariantCoordinateTuple(rawInput, gVariant);
                    const haveNumericVariantId = variantId && /^\d+$/.test(variantId);
                    // cDNA forms used to recognise indel records, which carry no
                    // comparable ref/alt: the user's own c. notation plus every
                    // transcript's c. notation we resolved for this variant.
                    const recoveryCdnaForms = [
                        typeof targetCdnaGlobal !== 'undefined' ? targetCdnaGlobal : '',
                        ...(Array.isArray(transcriptsList) ? transcriptsList.map((t) => t && t.cDNA) : [])
                    ].filter(Boolean);
                    if (!haveNumericVariantId && !codonOnlyResolutionGlobal && !nameShared
                        && recoveryTuple && recoveryTuple.chrom && recoveryTuple.pos) {
                        try {
                            const chrR = recoveryTuple.chrom.replace(/^chr/i, '');
                            const posR = Number(recoveryTuple.pos);
                            prefetchedNearby = await fetchClinvarRegionVariants(chrR, posR, 30);
                            if (!isCurrentSearch()) return;
                            const match = findExactClinvarRegionMatch(prefetchedNearby.variants, recoveryTuple, recoveryCdnaForms);
                            if (match && match.id && /^\d+$/.test(String(match.id))) {
                                variantId = String(match.id);
                                clinVarLink = `https://www.ncbi.nlm.nih.gov/clinvar/variation/${variantId}/`;
                                recoveredSignificance = match.germline || '';
                                recoveredFromRegion = true;
                            }
                        } catch (e) {
                            console.warn('ClinVar exact-match recovery failed', e);
                        }
                    }
                }
                // Build ClinVar card
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'ClinVar';
                applyCardTheme(card, 'ClinVar');
                card.appendChild(title);
                const content = document.createElement('div');
                content.className = 'card-content';
                // Variation ID line if present
                if (variantId) {
                    const spanVar = document.createElement('div');
                    spanVar.innerHTML = `<strong>Variation ID:</strong> ${escapeHtml(variantId)}`;
                    content.appendChild(spanVar);
                }
                // Significance summary. Kept in a reference so the per-variant VCV
                // lookup below can fill it in when the significance was only recoverable
                // from the live ClinVar record (and not from MyVariant.info).
                const spanSig = document.createElement('div');
                let haveSignificance = false;
                if (sigSummary.length > 0) {
                    spanSig.innerHTML = `<strong>Clinical significance:</strong> ${sigSummary.map(escapeHtml).join('; ')}`;
                    haveSignificance = true;
                } else if (recoveredSignificance) {
                    spanSig.innerHTML = `<strong>Clinical significance:</strong> ${escapeHtml(recoveredSignificance)}`;
                    haveSignificance = true;
                } else {
                    spanSig.innerHTML = `<strong>Clinical significance:</strong> N/A`;
                }
                content.appendChild(spanSig);
                // Note when the variant was matched via the live ClinVar region query
                // rather than the MyVariant.info annotation, for transparency.
                if (recoveredFromRegion) {
                    const recNote = document.createElement('div');
                    recNote.style.cssText = 'font-size:0.78rem;color:#6b7280;margin-top:1px;';
                    recNote.textContent = "Matched via live ClinVar query — MyVariant.info's ClinVar mirror has no record for this allele.";
                    content.appendChild(recNote);
                }
                // ClinGen expert-panel (VCEP) classification, when one exists —
                // higher-confidence than aggregate ClinVar for covered variants.
                // Most variants have no VCEP record; the line only renders on a hit.
                if (!codonOnlyResolutionGlobal && isGenomicVariant(gVariant)) {
                    const clingenDiv = document.createElement('div');
                    content.appendChild(clingenDiv);
                    fetchClingenErepo(gVariant).then((cg) => {
                        if (!cg || !isCurrentSearch()) return;
                        aiReviewExtras.clingen_erepo = cg;
                        const first = cg.entries[0];
                        const extraCount = cg.total - 1;
                        const href = safeUrl(first.url);
                        clingenDiv.innerHTML = '<strong>ClinGen expert panel:</strong> '
                            + `<span style="font-weight:600;display:inline;color:${getPathogenicityColor(first.classification)}">${escapeHtml(first.classification)}</span>`
                            + `${first.panel ? ` — ${escapeHtml(first.panel)}` : ''}${first.published ? ` (${escapeHtml(first.published)})` : ''}`
                            + (href ? ` <a href="${escapeHtml(href)}" target="_blank" rel="noopener noreferrer">View ↗</a>` : '')
                            + (extraCount > 0 ? ` <span style="color:#6b7280;display:inline">+${extraCount} more condition${extraCount === 1 ? '' : 's'}</span>` : '');
                    }).catch((err) => { console.warn('ClinGen eRepo fetch failed', err); });
                }
                // Conditions summary (show up to 3, rest collapsed)
                if (conditionsList.length > 0) {
                    const spanCond = document.createElement('div');
                    const displayConds = conditionsList.slice(0, 3).map(escapeHtml).join(', ');
                    spanCond.innerHTML = `<strong>Conditions:</strong> ${displayConds}${conditionsList.length > 3 ? '…' : ''}`;
                    content.appendChild(spanCond);
                }
                // Start the exact record lookup as the card renders. The AI
                // actions await the same request, including a recovered VCV ID.
                if (/^\d+$/.test(variantId) && !codonOnlyResolutionGlobal && !nameShared) {
                    clinvarVariantId = variantId;
                    const liveEvidence = document.createElement('div');
                    content.appendChild(liveEvidence);
                    appendEvidenceText(liveEvidence, 'Loading ClinVar submission evidence…');
                    getClinvarRecord().then(cvData => {
                        if (!isCurrentSearch()) return;
                        aiReviewExtras.clinvar_variant_record = cvData;
                        liveEvidence.replaceChildren();
                        if (!haveSignificance && cvData.germline?.description) {
                            spanSig.innerHTML = `<strong>Clinical significance:</strong> ${escapeHtml(cvData.germline.description)}`;
                        }
                        for (const [label, classification] of [
                            ['Somatic clinical impact', cvData.somatic], ['Oncogenicity', cvData.oncogenicity]
                        ]) {
                            if (!classification?.description) continue;
                            const line = document.createElement('div');
                            line.innerHTML = `<strong>${label}:</strong> ${escapeHtml(classification.description)}`;
                            liveEvidence.appendChild(line);
                        }
                        if (cvData.somaticConditions?.length) {
                            const details = appendEvidenceDetails(liveEvidence, `Somatic conditions (${cvData.somaticConditions.length})`);
                            const list = document.createElement('ul');
                            for (const condition of cvData.somaticConditions) {
                                const entry = document.createElement('li');
                                const impact = [condition.tier, condition.assertionType, condition.clinSig].filter(Boolean).join(' — ');
                                entry.textContent = [condition.condition, impact].filter(Boolean).join(' · ');
                                list.appendChild(entry);
                            }
                            details.appendChild(list);
                        }
                        appendClinvarSubmissions(liveEvidence, cvData);
                    }).catch(error => {
                        if (isCurrentSearch()) liveEvidence.textContent = 'ClinVar submission evidence unavailable.';
                        console.warn('ClinVar variant fetch failed', error);
                    });
                }
                // Same protein change in ClinVar (any underlying nucleotide change).
                //
                // Shown up here — above the nearby-region section — because same
                // amino-acid evidence is usually more relevant than nearby variants.
                // ClinVar groups by protein consequence ("CTNNB1 G34R" returns both
                // c.100G>C and c.100G>A), and the tumor/condition associations for a
                // Tier I somatic change are often split across those alternate
                // nucleotide changes, so we list each record's conditions here.
                {
                    const spAnns = annotation?.snpeff?.ann
                        ? (Array.isArray(annotation.snpeff.ann) ? annotation.snpeff.ann : [annotation.snpeff.ann])
                        : [];
                    const hgvsP = (spAnns.find((a) => a.hgvs_p) || {}).hgvs_p || '';
                    const queryPC = parseProteinChange(targetProtGlobal)
                        || parseProteinChange(protein)
                        || (!selectedTranscript ? parseProteinChange(hgvsP) : null);
                    const firstGene = geneNames ? geneNames.split(',')[0].trim() : '';
                    if (queryPC && firstGene) {
                        const threeRef = aaSingleToThree(queryPC.ref);
                        const threeAlt = aaSingleToThree(queryPC.alt);
                        const changeForms = [];
                        if (threeRef && threeAlt) changeForms.push(`${threeRef}${queryPC.pos}${threeAlt}`);
                        changeForms.push(`${queryPC.ref}${queryPC.pos}${queryPC.alt}`);
                        const pcKey = `p.${queryPC.ref}${queryPC.pos}${queryPC.alt}`;
                        try {
                            // Primary source: the gene+change proxy. It can fail transiently
                            // (NCBI eUtils rate limits), so degrade to the region pull, which
                            // for same-codon alternate alleles already holds the match. Reuse a
                            // prefetched region pull when present; otherwise only reach for one
                            // when the protein search returned nothing.
                            let protMatches = [];
                            try {
                                ({ variants: protMatches } = await fetchClinvarProteinVariants(firstGene, changeForms));
                            } catch (protErr) {
                                console.warn('ClinVar protein-change query failed; using region records only', protErr);
                            }
                            let fallbackVariants = (prefetchedNearby && prefetchedNearby.variants) || [];
                            if (protMatches.length === 0 && fallbackVariants.length === 0) {
                                try {
                                    const tup = buildVariantCoordinateTuple(rawInput, gVariant);
                                    if (tup && tup.chrom && tup.pos) {
                                        prefetchedNearby = await fetchClinvarRegionVariants(tup.chrom.replace(/^chr/i, ''), Number(tup.pos), 30);
                                        fallbackVariants = prefetchedNearby.variants || [];
                                    }
                                } catch (regErr) {
                                    console.warn('ClinVar region fallback for protein match failed', regErr);
                                }
                            }
                            // Keep only exact protein-change matches (the free-text search is
                            // recall-oriented); region records catch same-codon alternate
                            // alleles the protein search can under-recall. protMatches are
                            // richer (they carry conditions), so they win de-duplication.
                            const seen = new Set();
                            const sameProt = [];
                            [...protMatches, ...fallbackVariants].forEach((v) => {
                                const pc = parseProteinChange(v.title) || parseProteinChange(v.variationName);
                                if (sameProteinChange(pc, queryPC) && !seen.has(String(v.id))) {
                                    seen.add(String(v.id));
                                    sameProt.push(v);
                                }
                            });
                            if (sameProt.length > 0) {
                                // Queried allele first, then the rest.
                                sameProt.sort((a, b) => {
                                    const aq = variantId && String(a.id) === String(variantId) ? 0 : 1;
                                    const bq = variantId && String(b.id) === String(variantId) ? 0 : 1;
                                    return aq - bq;
                                });
                                const block = document.createElement('div');
                                block.style.cssText = 'margin-top:8px;';
                                const header = document.createElement('div');
                                header.style.cssText = 'font-size:0.9rem;font-weight:600;';
                                header.textContent = `Same protein change (${pcKey}) in ClinVar: ${sameProt.length}`;
                                block.appendChild(header);
                                const note = document.createElement('div');
                                note.style.cssText = 'font-size:0.75rem;color:#6b7280;margin:1px 0 4px;';
                                // The "belongs to a different nucleotide change" caveat only makes
                                // sense when the list actually contains an alternate allele. For a
                                // protein-level query (e.g. "BRAF V600E") that resolves to a single
                                // record — the queried variant itself — it would read as a false
                                // mismatch warning, so drop it in that case.
                                const queriedInList = variantId ? sameProt.filter((v) => String(v.id) === String(variantId)).length : 0;
                                const alternateNtCount = sameProt.length - queriedInList;
                                let noteText = 'Records with the same amino-acid change; conditions/tumors are listed per record.';
                                if (alternateNtCount > 0) {
                                    noteText += ' An alternate nucleotide change’s classification is that record’s own and may differ from the queried variant.';
                                }
                                note.textContent = noteText;
                                block.appendChild(note);
                                sameProt.forEach((v) => {
                                    const isQueried = variantId && String(v.id) === String(variantId);
                                    const cLabel = (String(v.title || '').match(/c\.[A-Za-z0-9>_+*\-]+/) || [])[0]
                                        || v.title || `Variation ${v.id}`;
                                    const entry = document.createElement('div');
                                    entry.style.cssText = `margin:0 0 6px;padding-left:0.55rem;border-left:3px solid ${isQueried ? '#6366f1' : '#e5e7eb'};`;
                                    const head = document.createElement('div');
                                    head.style.cssText = 'font-size:0.83rem;font-weight:600;';
                                    head.innerHTML = `<a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/${v.id}/" target="_blank" rel="noopener noreferrer">${escapeHtml(cLabel)}</a>`
                                        + (isQueried ? ' <em style="font-weight:normal">(queried variant)</em>' : '');
                                    entry.appendChild(head);
                                    const clsBits = [];
                                    if (v.germline) {
                                        const gcolor = getPathogenicityColor(v.germline, v);
                                        const stars = clinvarReviewStars(v.review);
                                        clsBits.push(`Germline: <span style="color:${gcolor};font-weight:600;display:inline">${escapeHtml(v.germline)}</span>${stars ? ' ' + stars : ''}`);
                                    }
                                    if (v.somatic) clsBits.push(`Somatic: <strong>${escapeHtml(v.somatic)}</strong>`);
                                    if (v.oncogenicity) clsBits.push(`Oncogenicity: <strong>${escapeHtml(v.oncogenicity)}</strong>`);
                                    if (clsBits.length === 0) clsBits.push('<span style="color:#6b7280;display:inline">See ClinVar</span>');
                                    // One classification per line so the narrow card wraps cleanly.
                                    clsBits.forEach((bit) => {
                                        const clsDiv = document.createElement('div');
                                        clsDiv.style.cssText = 'font-size:0.8rem;';
                                        clsDiv.innerHTML = bit;
                                        entry.appendChild(clsDiv);
                                    });
                                    if (Array.isArray(v.conditions) && v.conditions.length > 0) {
                                        const condDiv = document.createElement('div');
                                        condDiv.style.cssText = 'font-size:0.78rem;color:#4b5563;';
                                        condDiv.innerHTML = `<strong>Conditions:</strong> ${v.conditions.map(escapeHtml).join('; ')}`;
                                        entry.appendChild(condDiv);
                                    }
                                    block.appendChild(entry);
                                });
                                content.appendChild(block);
                                // Expose to the AI review context.
                                aiReviewExtras.same_protein_change_clinvar_variants = sameProt.map((v) => ({
                                    id: v.id, title: v.title, classification: v.germline || null,
                                    somatic_clinical_impact: v.somatic || null, oncogenicity: v.oncogenicity || null,
                                    review_status: v.review || null, conditions: v.conditions || [], pos: v.pos ?? null
                                }));
                            }
                        } catch (e) {
                            console.warn('ClinVar protein-change section failed', e);
                        }
                    }
                }
                // Link to ClinVar
                const linkEl = document.createElement('a');
                linkEl.href = clinVarLink;
                linkEl.target = '_blank';
                linkEl.rel = 'noopener noreferrer';
                linkEl.textContent = 'View on ClinVar';
                content.appendChild(linkEl);
                // Nearby ClinVar variants (±30 bp, GRCh37).
                const tuple = buildVariantCoordinateTuple(rawInput, gVariant);
                if (tuple && tuple.chrom && tuple.pos) {
                    const chr = tuple.chrom.replace(/^chr/i, '');
                    const posNum = Number(tuple.pos);
                    const regionLink = document.createElement('a');
                    regionLink.href = `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(`${chr}[Chromosome] AND ${Math.max(1, posNum - 30)}:${posNum + 30}[Base Position for Assembly GRCh37]`)}`;
                    regionLink.target = '_blank';
                    regionLink.rel = 'noopener noreferrer';
                    regionLink.style.display = 'block';
                    regionLink.textContent = 'Search region in ClinVar';
                    content.appendChild(regionLink);
                    try {
                        // Reuse the region pull already performed during fallback recovery
                        // (same chrom/pos/window) to avoid a duplicate eutils call.
                        const { variants: nearby, total: nearbyTotal } = prefetchedNearby
                            || await fetchClinvarRegionVariants(chr, posNum, 30);
                        aiReviewExtras.nearby_clinvar_variants = nearby;

                        // Detect gene strand from snpEff annotation to orient plot 5'→3'.
                        const snpEffAnns = annotation?.snpeff?.ann
                            ? (Array.isArray(annotation.snpeff.ann) ? annotation.snpeff.ann : [annotation.snpeff.ann])
                            : [];
                        const plotMinusStrand = snpEffAnns.some(a => a.strand === '-' || a.strand === -1);

                        // Extract canonical c. position (e.g. c.454 → 454) from the snpEff annotation
                        // that has a protein change; used to compute transcript-agnostic protein positions.
                        const canonicalAnn = snpEffAnns.find(a => a.hgvs_p);
                        const queryHgvsP = selectedTranscript ? protein : canonicalAnn?.hgvs_p || '';
                        const queryProteinPos = parseProteinPos(queryHgvsP);
                        const queryC = parseCdnaCoordinate(selectedTranscript?.cDNA || canonicalAnn?.hgvs_c || '');

                        if (nearby.length > 0) {
                            const nearbyTitle = document.createElement('div');
                            nearbyTitle.style.cssText = 'font-size:0.86rem;font-weight:600;margin-top:0.5rem;';
                            const truncated = nearbyTotal > nearby.length ? ` of ${nearbyTotal} total` : '';
                            nearbyTitle.textContent = `Nearby ClinVar variants (±30 bp): ${nearby.length}${truncated}`;
                            content.appendChild(nearbyTitle);

                            // The plots center on the first base the query actually
                            // affects, not the VCF anchor base — ClinVar places its
                            // records at the affected base, so centering on the anchor
                            // put every indel query one base off from its own record.
                            const querySpan = getQueryAffectedSpan(tuple);
                            const plotCenter = querySpan ? querySpan.start : posNum;

                            // Ring the region record that IS the queried variant (matched
                            // on position + alleles for SNVs, on c. notation for indels —
                            // the same conservative matcher the ClinVar-recovery path uses).
                            const queryCdnaForms = snpEffAnns.map(a => a.hgvs_c).filter(Boolean);
                            const queriedRecord = findExactClinvarRegionMatch(nearby, tuple, queryCdnaForms);
                            const highlightId = queriedRecord ? queriedRecord.id : null;

                            // Genomic (g.) lollipop plot — display ±10 bp even though data covers ±30
                            const plotWrap = document.createElement('div');
                            plotWrap.style.cssText = 'margin:6px 0 4px;';
                            plotWrap.appendChild(buildLollipopPlot(nearby, plotCenter, plotMinusStrand, { range: 10, querySpan, highlightId }));
                            content.appendChild(plotWrap);

                            // Protein (p.) lollipop plot — uses genomic-offset positions for
                            // alignment. The snpEff c. coordinate names the first affected
                            // base in transcript orientation, so anchor the offset mapping
                            // at that base (span start on plus strand, span end on minus).
                            if (queryProteinPos !== null && queryC !== null) {
                                const queryCAnchorPos = querySpan
                                    ? (plotMinusStrand ? querySpan.stop : querySpan.start)
                                    : posNum;
                                const protPlot = buildProteinLollipopPlot(
                                    nearby, queryProteinPos,
                                    { queryGenomicPos: queryCAnchorPos, queryC, minusStrand: plotMinusStrand, queryGenomicSpan: querySpan, highlightId }
                                );
                                if (protPlot) {
                                    const protPlotWrap = document.createElement('div');
                                    protPlotWrap.style.cssText = 'margin:10px 0 4px;';
                                    const protPlotTitle = document.createElement('div');
                                    protPlotTitle.style.cssText = 'font-size:0.82rem;font-weight:600;margin-bottom:2px;';
                                    protPlotTitle.textContent = 'Protein position (p.)';
                                    protPlotWrap.appendChild(protPlotTitle);
                                    protPlotWrap.appendChild(protPlot);
                                    content.appendChild(protPlotWrap);
                                }
                            }

                            // Condensed variant list (collapsed by default)
                            const listDet = document.createElement('details');
                            listDet.style.marginTop = '4px';
                            const listSum = document.createElement('summary');
                            listSum.style.cssText = 'font-size:0.82rem;font-weight:normal;';
                            listSum.textContent = 'Show variant list';
                            listDet.appendChild(listSum);
                            const ul = document.createElement('ul');
                            ul.style.cssText = 'margin-top:0.4rem;font-size:0.8rem;padding-left:1.2rem;line-height:1.5;';
                            nearby.forEach((v) => {
                                const li = document.createElement('li');
                                const effective = getClinvarEffectiveClassification(v);
                                const color = getPathogenicityColor(effective.label, v);
                                const sigLabel = effective.label
                                    ? `${effective.label}${effective.fromSomatic ? ' (somatic)' : ''}`
                                    : 'Unknown';
                                const sigSpan = `<span style="color:${color};font-weight:600">${escapeHtml(sigLabel)}</span>`;
                                const posInfo = v.pos
                                    ? ` · pos ${escapeHtml(String(v.pos))}${v.stop && Number(v.stop) !== Number(v.pos) ? `–${escapeHtml(String(v.stop))}` : ''}`
                                    : '';
                                const cvLink = `<a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/${encodeURIComponent(v.id)}/" target="_blank" rel="noopener noreferrer">${escapeHtml(String(v.id))}</a>`;
                                li.innerHTML = `${sigSpan}${posInfo} — ${v.title ? escapeHtml(v.title) : cvLink}`;
                                ul.appendChild(li);
                            });
                            listDet.appendChild(ul);
                            content.appendChild(listDet);
                        }
                    } catch (e) {
                        console.warn('ClinVar regional query failed', e);
                        const errNote = document.createElement('div');
                        errNote.style.cssText = 'font-size:0.82rem;color:#9ca3af;margin-top:4px;';
                        errNote.textContent = 'Region data unavailable.';
                        content.appendChild(errNote);
                    }
                }
                // Details: list RCV entries if more than one
                if (rcvDetails.length > 0) {
                    const detailsEl = document.createElement('details');
                    const summaryEl = document.createElement('summary');
                    summaryEl.textContent = 'Show RCV details';
                    detailsEl.appendChild(summaryEl);
                    const ul = document.createElement('ul');
                    ul.style.marginTop = '0.5rem';
                    rcvDetails.forEach((rc) => {
                        const li = document.createElement('li');
                        const parts = [];
                        if (rc.accession) parts.push(rc.accession);
                        if (rc.significance) parts.push(rc.significance);
                        if (rc.condition) parts.push(rc.condition);
                        if (rc.review) parts.push(rc.review);
                        li.textContent = parts.join(' | ');
                        ul.appendChild(li);
                    });
                    detailsEl.appendChild(ul);
                    content.appendChild(detailsEl);
                }
                if (!isCurrentSearch()) return;
                card.appendChild(content);
                cardsContainer.appendChild(card);
            }
            // Card: CIViC (always shown)
            {
                const entries = Array.isArray(annotation.cgi) ? annotation.cgi : (Array.isArray(annotation.civic) ? annotation.civic : []);
                const legacy = (annotation.civic && typeof annotation.civic === 'object' && !Array.isArray(annotation.civic)) ? annotation.civic : null;
                const hasMyVariantData = entries.length > 0 || legacy;

                const card = document.createElement('div');
                card.className = 'card';
                const civicTitle = document.createElement('h3');
                civicTitle.textContent = 'CIViC';
                applyCardTheme(card, 'CIViC');
                card.appendChild(civicTitle);
                const content = document.createElement('div');
                content.className = 'card-content';

                const addLine = (label, value) => {
                    if (value === null || value === undefined || value === '') return;
                    const div = document.createElement('div');
                    div.style.marginBottom = '0.2rem';
                    div.innerHTML = `<strong>${escapeHtml(label)}:</strong> ${escapeHtml(value)}`;
                    content.appendChild(div);
                };

                // Determine gene name and protein change for links and API call
                const civicGene = legacy?.gene?.name || (geneNames ? geneNames.split(',')[0].trim() : '');
                const rawProtein = String(protein || '').replace(/<[^>]+>/g, '');
                const firstProtein = rawProtein.split(',')[0].trim();
                const annotationProtein = firstProtein.includes(':') ? firstProtein.split(':').slice(1).join(':').trim() : firstProtein;
                const bestCivicEntry = findBestCivicEntryForProtein(entries, annotationProtein);
                const civicProtein = legacy?.variant?.name || bestCivicEntry?.protein_change || annotationProtein;

                // Variant link: use a known variant ID immediately if available. Otherwise, keep
                // it hidden until the CIViC API callback resolves an exact variant page.
                const encodedCivicGene = encodeURIComponent(civicGene || '');
                const civicVariantSearchTerm = civicProtein || '';
                const encodedCivicVariantQuery = civicVariantSearchTerm
                    ? `${encodedCivicGene}+${encodeURIComponent(civicVariantSearchTerm)}`
                    : encodedCivicGene;
                const linksDiv = document.createElement('div');
                linksDiv.style.marginBottom = '0.4rem';
                let variantLinkEl = null;
                let variantSepNode = null;
                let geneLinkEl = null;
                const legacyVariantId = legacy?.variant_id;
                if (civicGene) {
                    variantLinkEl = document.createElement('a');
                    if (legacyVariantId) {
                        variantLinkEl.href = `https://civicdb.org/variants/${legacyVariantId}/summary`;
                    } else {
                        variantLinkEl.href = `https://civicdb.org/search?query=${encodedCivicVariantQuery}`;
                        if (!civicVariantSearchTerm) variantLinkEl.style.display = 'none';
                    }
                    variantLinkEl.target = '_blank';
                    variantLinkEl.rel = 'noopener noreferrer';
                    variantLinkEl.textContent = 'View variant on CIViC';
                    linksDiv.appendChild(variantLinkEl);
                    variantSepNode = document.createTextNode((legacyVariantId || civicVariantSearchTerm) ? ' | ' : '');
                    linksDiv.appendChild(variantSepNode);
                    geneLinkEl = document.createElement('a');
                    geneLinkEl.href = `https://civicdb.org/search?query=${encodedCivicGene}`;
                    geneLinkEl.target = '_blank';
                    geneLinkEl.rel = 'noopener noreferrer';
                    geneLinkEl.textContent = 'View gene on CIViC';
                    linksDiv.appendChild(geneLinkEl);
                }
                content.appendChild(linksDiv);

                // Display MyVariant.info CIViC data (clinically prioritised)
                if (hasMyVariantData) {
                    let evidenceItemsForDetails = [];
                    if (legacy) {
                        const mp = legacy?.molecularProfiles;
                        const legacyItems = Array.isArray(mp)
                            ? mp.flatMap((p) => Array.isArray(p?.evidenceItems) ? p.evidenceItems : [])
                            : (Array.isArray(mp?.evidenceItems) ? mp.evidenceItems : []);
                        evidenceItemsForDetails = legacyItems;

                        const diseases = new Set(), drugs = new Set();
                        const byType = {};
                        legacyItems.forEach((item) => {
                            if (item?.disease?.name) diseases.add(String(item.disease.name));
                            if (Array.isArray(item?.therapies)) item.therapies.forEach((t) => { if (t?.name) drugs.add(String(t.name)); });
                            const t = item?.evidenceType || 'OTHER';
                            byType[t] = (byType[t] || 0) + 1;
                        });

                        addLine('Gene', legacy?.gene?.name);
                        addLine('Variant', legacy?.variant?.name || legacy?.name);
                        if (legacyItems.length > 0) {
                            const typeSummary = Object.entries(byType).sort(([,a],[,b]) => b - a)
                                .map(([t, n]) => `${t} (${n})`).join(', ');
                            addLine('Evidence', `${legacyItems.length} items — ${typeSummary}`);
                        }
                        if (diseases.size > 0) addLine('Diseases', Array.from(diseases).slice(0, 4).join(', '));
                        if (drugs.size > 0) addLine('Therapies', Array.from(drugs).slice(0, 4).join(', '));

                        // Highlight top predictive/prognostic evidence
                        const topItems = legacyItems
                            .filter((i) => ['PREDICTIVE', 'PROGNOSTIC', 'DIAGNOSTIC'].includes(String(i?.evidenceType || '').toUpperCase()))
                            .sort((a, b) => {
                                const order = { A: 0, B: 1, C: 2, D: 3, E: 4 };
                                return (order[String(a?.evidenceLevel || '').toUpperCase()] ?? 9) - (order[String(b?.evidenceLevel || '').toUpperCase()] ?? 9);
                            });
                        if (topItems.length > 0) {
                            const ti = topItems[0];
                            const parts = [
                                ti?.disease?.name,
                                Array.isArray(ti?.therapies) ? ti.therapies.map((x) => x.name).join(', ') : null,
                                ti?.significance ? `Sig: ${ti.significance}` : null,
                                ti?.evidenceLevel ? `Level ${ti.evidenceLevel}` : null
                            ].filter(Boolean);
                            addLine('Top clinical evidence', parts.join(' — '));
                        }
                    } else {
                        // Array-format entries (annotation.cgi)
                        evidenceItemsForDetails = entries;
                        const diseases = new Set(), drugs = new Set();
                        const byType = {};
                        entries.forEach((e) => {
                            if (e?.primary_disease) diseases.add(String(e.primary_disease));
                            if (Array.isArray(e?.drugs)) e.drugs.forEach((d) => drugs.add(String(d)));
                            const t = e?.evidence_type || 'OTHER';
                            byType[t] = (byType[t] || 0) + 1;
                        });
                        const typeSummary = Object.entries(byType).sort(([,a],[,b]) => b - a)
                            .map(([t, n]) => `${t} (${n})`).join(', ');
                        if (entries.length > 0) addLine('Evidence', `${entries.length} items — ${typeSummary}`);
                        if (diseases.size > 0) addLine('Diseases', Array.from(diseases).slice(0, 4).join(', '));
                        if (drugs.size > 0) addLine('Therapies', Array.from(drugs).slice(0, 4).join(', '));
                    }

                    // Collapsible evidence table (sorted: high-level predictive first)
                    if (evidenceItemsForDetails.length > 0) {
                        const levelOrder = { A: 0, B: 1, C: 2, D: 3, E: 4 };
                        const typeOrder = { PREDICTIVE: 0, PROGNOSTIC: 1, DIAGNOSTIC: 2, PREDISPOSING: 3 };
                        const sorted = [...evidenceItemsForDetails].sort((a, b) => {
                            const ta = String(a?.evidenceType || a?.evidence_type || '').toUpperCase();
                            const tb = String(b?.evidenceType || b?.evidence_type || '').toUpperCase();
                            const typeDiff = (typeOrder[ta] ?? 9) - (typeOrder[tb] ?? 9);
                            if (typeDiff !== 0) return typeDiff;
                            const la = String(a?.evidenceLevel || a?.evidence_level || '').toUpperCase();
                            const lb = String(b?.evidenceLevel || b?.evidence_level || '').toUpperCase();
                            return (levelOrder[la] ?? 9) - (levelOrder[lb] ?? 9);
                        });

                        const evDetails = document.createElement('details');
                        const evSum = document.createElement('summary');
                        evSum.textContent = `MyVariant evidence details (${evidenceItemsForDetails.length})`;
                        evDetails.appendChild(evSum);
                        const evTable = document.createElement('table');
                        evTable.style.cssText = 'width:100%;border-collapse:collapse;font-size:0.8rem;margin-top:4px;';
                        const thead = evTable.createTHead();
                        const hrow = thead.insertRow();
                        ['Type', 'Lvl', 'Disease', 'Therapies', 'Significance'].forEach((h) => {
                            const th = document.createElement('th');
                            th.textContent = h;
                            th.style.cssText = 'text-align:left;padding:2px 5px;background:#f3f4f6;font-size:0.78rem;';
                            hrow.appendChild(th);
                        });
                        const tbody = evTable.createTBody();
                        sorted.slice(0, 25).forEach((item) => {
                            const tr = tbody.insertRow();
                            const type = item?.evidenceType || item?.evidence_type || 'N/A';
                            const lvl = item?.evidenceLevel || item?.evidence_level || '';
                            const disease = item?.disease?.name || item?.primary_disease || 'N/A';
                            const therapies = Array.isArray(item?.therapies) ? item.therapies.map((t) => t.name).join(', ')
                                : (Array.isArray(item?.drugs) ? item.drugs.join(', ') : 'N/A');
                            const sig = item?.significance || item?.clinicalSignificance || 'N/A';
                            [type, lvl ? `L${lvl}` : 'N/A', disease, therapies, sig].forEach((val) => {
                                const td = tr.insertCell();
                                td.textContent = val;
                                td.style.cssText = 'padding:2px 5px;border-bottom:1px solid #f0f0f0;vertical-align:top;';
                            });
                        });
                        evDetails.appendChild(evTable);
                        if (evidenceItemsForDetails.length > 25) {
                            const more = document.createElement('div');
                            more.style.cssText = 'font-size:0.78rem;color:#666;padding:3px 5px;';
                            more.textContent = `Showing 25 of ${evidenceItemsForDetails.length} items (sorted by evidence type and level).`;
                            evDetails.appendChild(more);
                        }
                        content.appendChild(evDetails);
                    }
                } else {
                    const noData = document.createElement('div');
                    noData.style.cssText = 'color:#6b7280;font-size:0.9rem;margin:0.3rem 0;';
                    noData.textContent = 'No CIViC data in MyVariant annotation for this variant.';
                    content.appendChild(noData);
                }

                // CivicDB API section (async, non-blocking)
                const civicApiDiv = document.createElement('div');
                civicApiDiv.style.marginTop = '0.5rem';
                const civicApiSpinner = document.createElement('div');
                civicApiSpinner.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
                civicApiSpinner.textContent = 'Loading CIViC API data…';
                civicApiDiv.appendChild(civicApiSpinner);
                content.appendChild(civicApiDiv);
                card.appendChild(content);
                cardsContainer.appendChild(card);

                if (civicGene) {
                    fetchCivicApiData(civicGene, civicProtein).then((civicApiData) => {
                        aiReviewExtras.civic_api = civicApiData;
                        civicApiDiv.innerHTML = '';
                        if (!civicApiData) {
                            civicApiDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">CIViC API not accessible from browser — use the links above to search CIViC directly.</div>';
                            return;
                        }
                        const { gene: apiGene, matchedVariant, assertions } = civicApiData;
                        if (!apiGene) {
                            civicApiDiv.innerHTML = `<div style="font-size:0.82rem;color:#9ca3af;">Gene "${escapeHtml(civicGene)}" not found in CIViC.</div>`;
                            return;
                        }

                        // Upgrade gene link to the specific feature page now that we have the numeric ID
                        if (apiGene.id && geneLinkEl) {
                            geneLinkEl.href = `https://civicdb.org/features/${apiGene.id}/summary`;
                        }

                        // Upgrade variant link to specific variant page if we matched one, and reveal it if it was hidden
                        if (matchedVariant?.id && variantLinkEl) {
                            variantLinkEl.href = `https://civicdb.org/variants/${matchedVariant.id}/summary`;
                            variantLinkEl.style.display = '';
                            if (variantSepNode) variantSepNode.nodeValue = ' | ';
                            variantLinkEl.textContent = 'View variant on CIViC';
                        }

                        const geneLevelHeading = document.createElement('div');
                        geneLevelHeading.style.cssText = 'font-size:0.9rem;font-weight:600;margin:0.45rem 0 0.25rem;';
                        geneLevelHeading.textContent = 'Gene-level data from CIViC:';
                        civicApiDiv.appendChild(geneLevelHeading);

                        // Show top AMP assertion level prominently
                        if (assertions && assertions.length > 0) {
                            const topAssert = assertions[0];
                            const ampLevel = topAssert.ampLevel || topAssert.significance || '';
                            if (ampLevel) {
                                const ampEl = document.createElement('div');
                                ampEl.style.cssText = 'font-size:0.9rem;font-weight:600;margin-bottom:4px;';
                                ampEl.innerHTML = `<strong>AMP/ACMG tier (CIViC):</strong> ${escapeHtml(ampLevel)}`;
                                civicApiDiv.appendChild(ampEl);
                            }
                        }

                        // Matched variant info + variant types
                        if (matchedVariant) {
                            const vTypes = Array.isArray(matchedVariant.variantTypes?.nodes)
                                ? matchedVariant.variantTypes.nodes.map((vt) => vt.name).filter(Boolean).join(', ')
                                : '';
                            const varEl = document.createElement('div');
                            varEl.style.fontSize = '0.88rem';
                            varEl.innerHTML = `<strong>CIViC variant:</strong> ${escapeHtml(matchedVariant.name)}${vTypes ? ` <span style="color:#6b7280">(${escapeHtml(vTypes)})</span>` : ''} — <a href="https://civicdb.org/variants/${encodeURIComponent(matchedVariant.id)}/summary" target="_blank" rel="noopener noreferrer">View ↗</a>`;
                            civicApiDiv.appendChild(varEl);
                        }

                        // Gene description (collapsible)
                        if (apiGene.description) {
                            const descDet = document.createElement('details');
                            const descSum = document.createElement('summary');
                            descSum.style.fontSize = '0.85rem';
                            descSum.textContent = 'CIViC gene description';
                            descDet.appendChild(descSum);
                            const descText = document.createElement('div');
                            descText.style.cssText = 'font-size:0.82rem;padding:4px 0;line-height:1.45;color:#374151;';
                            const desc = String(apiGene.description);
                            descText.textContent = desc.length > 600 ? desc.slice(0, 600) + '…' : desc;
                            descDet.appendChild(descText);
                            civicApiDiv.appendChild(descDet);
                        }

                        // Assertions table (AMP tiering — most clinically important)
                        if (assertions && assertions.length > 0) {
                            const assertDet = document.createElement('details');
                            const assertSum = document.createElement('summary');
                            assertSum.style.fontSize = '0.85rem';
                            assertSum.textContent = `CIViC assertions — AMP/ACMG (${assertions.length})`;
                            assertDet.appendChild(assertSum);
                            const aTable = document.createElement('table');
                            aTable.style.cssText = 'width:100%;border-collapse:collapse;font-size:0.79rem;margin-top:4px;';
                            const aThead = aTable.createTHead();
                            const aHrow = aThead.insertRow();
                            ['AMP Level', 'Significance', 'Disease', 'Therapies'].forEach((h) => {
                                const th = document.createElement('th');
                                th.textContent = h;
                                th.style.cssText = 'text-align:left;padding:2px 5px;background:#f3f4f6;font-size:0.77rem;';
                                aHrow.appendChild(th);
                            });
                            const aTbody = aTable.createTBody();
                            assertions.slice(0, 8).forEach((a) => {
                                const tr = aTbody.insertRow();
                                const amp = a.ampLevel || 'N/A';
                                const sig = a.clinicalSignificance || a.significance || 'N/A';
                                const disease = a.disease?.name || 'N/A';
                                const therapies = Array.isArray(a.therapies?.nodes)
                                    ? a.therapies.nodes.map((t) => t.name).join(', ')
                                    : (Array.isArray(a.therapies) ? a.therapies.join(', ') : 'N/A');
                                [amp, sig, disease, therapies].forEach((val) => {
                                    const td = tr.insertCell();
                                    td.textContent = val;
                                    td.style.cssText = 'padding:2px 5px;border-bottom:1px solid #f0f0f0;vertical-align:top;';
                                });
                            });
                            assertDet.appendChild(aTable);
                            civicApiDiv.appendChild(assertDet);
                        } else {
                            const noAssert = document.createElement('div');
                            noAssert.style.cssText = 'font-size:0.82rem;color:#6b7280;margin-top:2px;';
                            noAssert.textContent = 'No accepted CIViC assertions for this gene.';
                            civicApiDiv.appendChild(noAssert);
                        }

                        // Show total variant count for gene
                        const variantCount = Array.isArray(apiGene.variants?.nodes) ? apiGene.variants.nodes.length : 0;
                        if (variantCount > 0) {
                            const vcEl = document.createElement('div');
                            vcEl.style.cssText = 'font-size:0.8rem;color:#6b7280;margin-top:3px;';
                            vcEl.textContent = `${variantCount} variant${variantCount !== 1 ? 's' : ''} catalogued in CIViC for ${apiGene.name}.`;
                            civicApiDiv.appendChild(vcEl);
                        }
                    }).catch(() => {
                        civicApiDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">CIViC API unavailable.</div>';
                    });
                } else {
                    civicApiDiv.innerHTML = '';
                }
            }
            // Card: gnomAD
            {
                // Build a richer gnomAD card showing summary and optional population details.
                const getGnomadStats = (obj) => {
                    if (!obj) return null;
                    const stats = {};
                    // Overall AF, AC, AN
                    const afVal = obj.af;
                    const acVal = obj.ac;
                    const anVal = obj.an;
                    // Extract numeric values: these fields may be objects keyed by allele.
                    const extractNumeric = (v) => {
                        if (v === null || v === undefined) return null;
                        if (typeof v === 'number') return v;
                        if (typeof v === 'object') {
                            const keys = Object.keys(v);
                            if (keys.length > 0) return v[keys[0]];
                        }
                        return null;
                    };
                    stats.af = extractNumeric(afVal);
                    stats.ac = extractNumeric(acVal);
                    stats.an = extractNumeric(anVal);
                    // Population data: gather af_*, ac_*, an_* for major populations
                    const pops = ['afr','amr','eas','fin','nfe','oth','sas','asj'];
                    const popData = [];
                    pops.forEach((p) => {
                        const afKey = `af_${p}`;
                        const acKey = `ac_${p}`;
                        const anKey = `an_${p}`;
                        let af = obj.af ? obj.af[afKey] : undefined;
                        let ac = obj.ac ? obj.ac[acKey] : undefined;
                        let an = obj.an ? obj.an[anKey] : undefined;
                        // Only include populations with non-null values
                        if (af !== undefined || ac !== undefined || an !== undefined) {
                            // Convert undefined to null
                            af = (af !== undefined ? af : null);
                            ac = (ac !== undefined ? ac : null);
                            an = (an !== undefined ? an : null);
                            popData.push({ pop: p.toUpperCase(), af, ac, an });
                        }
                    });
                    stats.popData = popData;
                    return stats;
                };
                const gnomadExome = annotation.gnomad_exome || annotation.gnomad_exomes;
                const gnomadGenome = annotation.gnomad_genome || annotation.gnomad_genomes;
                const exomeStats = getGnomadStats(gnomadExome);
                const genomeStats = getGnomadStats(gnomadGenome);
                // Build gnomAD link. Prefer raw token input so indels can
                // still open a meaningful gnomAD variant/region page.
                const gnomadLink = buildGnomadVariantUrl(rawInput, gVariant, annotation && annotation._id, annotation && annotation.vcf);
                // A mitochondrial variant is in neither of the two data sets this
                // card reads; gnomAD's mitochondrial call set takes the lower section.
                const mitochondrialVariant = isMitochondrialChromosome(String(gVariant || '').split(':')[0]);
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'gnomAD';
                applyCardTheme(card, 'gnomAD');
                card.appendChild(title);
                const content = document.createElement('div');
                content.className = 'card-content';

                // ── v2.1.1 section (GRCh37, via myvariant.info) ──────────────────────
                const v2Header = document.createElement('div');
                v2Header.style.cssText = 'font-size:0.78rem;font-weight:600;color:#6b7280;margin-bottom:0.2rem;';
                v2Header.textContent = 'v2.1.1 · GRCh37 (via myvariant.info)';
                content.appendChild(v2Header);

                // Add overall AF and counts lines
                if (exomeStats) {
                    const exDiv = document.createElement('div');
                    const af = (exomeStats.af != null && !isNaN(exomeStats.af)) ? `${(exomeStats.af * 100).toFixed(4)}%` : 'N/A';
                    const ac = (exomeStats.ac != null ? exomeStats.ac : '—');
                    const an = (exomeStats.an != null ? exomeStats.an : '—');
                    exDiv.innerHTML = `<strong>Exome AF:</strong> ${af} <strong>AC/AN:</strong> ${ac}/${an}`;
                    content.appendChild(exDiv);
                }
                if (genomeStats) {
                    const gnDiv = document.createElement('div');
                    const afg = (genomeStats.af != null && !isNaN(genomeStats.af)) ? `${(genomeStats.af * 100).toFixed(4)}%` : 'N/A';
                    const acg = (genomeStats.ac != null ? genomeStats.ac : '—');
                    const ang = (genomeStats.an != null ? genomeStats.an : '—');
                    gnDiv.innerHTML = `<strong>Genome AF:</strong> ${afg} <strong>AC/AN:</strong> ${acg}/${ang}`;
                    content.appendChild(gnDiv);
                }
                if (!exomeStats && !genomeStats) {
                    const noV2 = document.createElement('div');
                    noV2.style.cssText = 'font-size:0.82rem;color:#9ca3af;';
                    noV2.textContent = mitochondrialVariant ? 'gnomAD v2.1.1 has no mitochondrial variants.' : 'No v2.1.1 data.';
                    content.appendChild(noV2);
                }
                // Link to gnomAD v2. Rendered synchronously from whatever the notation
                // gives us (variant page, or a region view for an indel), then upgraded
                // to the exact variant page once the reference-derived alleles land.
                const gnomadLinkEl = document.createElement('a');
                gnomadLinkEl.target = '_blank';
                gnomadLinkEl.rel = 'noopener noreferrer';
                gnomadLinkEl.textContent = 'View on gnomAD (v2.1.1)';
                gnomadLinkEl.href = gnomadLink || '';
                // (No v2 page exists for a mitochondrial variant; its link is below.)
                if (!gnomadLink || mitochondrialVariant) gnomadLinkEl.style.display = 'none';
                content.appendChild(gnomadLinkEl);
                getResolvedVcfAlleles().then((alleles) => {
                    if (!alleles || mitochondrialVariant) return;
                    const upgraded = buildGnomadVariantUrl(rawInput, gVariant, annotation && annotation._id, annotation && annotation.vcf, alleles);
                    if (!upgraded) return;
                    gnomadLinkEl.href = upgraded;
                    gnomadLinkEl.style.display = '';
                });
                // Add details for v2 population data if available
                if ((exomeStats && exomeStats.popData && exomeStats.popData.length > 0) || (genomeStats && genomeStats.popData && genomeStats.popData.length > 0)) {
                    const detailsEl = document.createElement('details');
                    const summaryEl = document.createElement('summary');
                    summaryEl.textContent = 'v2.1.1 population details';
                    detailsEl.appendChild(summaryEl);
                    const table = document.createElement('table');
                    table.style.width = '100%';
                    table.style.borderCollapse = 'collapse';
                    const thead = document.createElement('thead');
                    const hdrRow = document.createElement('tr');
                    ['Dataset','Population','AF','AC','AN'].forEach((text) => {
                        const th = document.createElement('th');
                        th.textContent = text;
                        th.style.textAlign = 'left';
                        th.style.padding = '0.25rem 0.5rem';
                        th.style.borderBottom = '1px solid #e0e0e0';
                        hdrRow.appendChild(th);
                    });
                    thead.appendChild(hdrRow);
                    table.appendChild(thead);
                    const tbody = document.createElement('tbody');
                    if (exomeStats && exomeStats.popData) {
                        exomeStats.popData.forEach((pd) => {
                            const tr = document.createElement('tr');
                            ['Exome', pd.pop,
                                (pd.af != null && !isNaN(pd.af)) ? `${(pd.af * 100).toFixed(4)}%` : '—',
                                pd.ac != null ? pd.ac : '—',
                                pd.an != null ? pd.an : '—'
                            ].forEach((val) => {
                                const td = document.createElement('td');
                                td.textContent = val;
                                td.style.padding = '0.25rem 0.5rem';
                                tr.appendChild(td);
                            });
                            tbody.appendChild(tr);
                        });
                    }
                    if (genomeStats && genomeStats.popData) {
                        genomeStats.popData.forEach((pd) => {
                            const tr = document.createElement('tr');
                            ['Genome', pd.pop,
                                (pd.af != null && !isNaN(pd.af)) ? `${(pd.af * 100).toFixed(4)}%` : '—',
                                pd.ac != null ? pd.ac : '—',
                                pd.an != null ? pd.an : '—'
                            ].forEach((val) => {
                                const td = document.createElement('td');
                                td.textContent = val;
                                td.style.padding = '0.25rem 0.5rem';
                                tr.appendChild(td);
                            });
                            tbody.appendChild(tr);
                        });
                    }
                    table.appendChild(tbody);
                    detailsEl.appendChild(scrollableTable(table, { intoPadding: true }));
                    content.appendChild(detailsEl);
                }

                // ── v4.1 section (GRCh38, direct gnomAD API) ─────────────────────────
                const divider = document.createElement('hr');
                divider.style.cssText = 'margin:0.5rem 0;border:none;border-top:1px solid #e5e7eb;';
                content.appendChild(divider);

                const v4Header = document.createElement('div');
                v4Header.style.cssText = 'font-size:0.78rem;font-weight:600;color:#6b7280;margin-bottom:0.2rem;';
                v4Header.textContent = mitochondrialVariant ? 'Mitochondrial call set (gnomAD API)' : 'v4.1 · GRCh38 (gnomAD API)';
                content.appendChild(v4Header);

                const v4Section = document.createElement('div');
                const v4Loading = document.createElement('div');
                v4Loading.style.cssText = 'font-size:0.82rem;color:#9ca3af;';
                v4Loading.textContent = mitochondrialVariant ? 'Loading gnomAD mitochondrial data…' : 'Loading gnomAD v4.1…';
                v4Section.appendChild(v4Loading);
                content.appendChild(v4Section);

                // ── Gene constraint (pLI / LOEUF / missense Z) ───────────────────
                {
                    const genesForConstraint = geneNames ? geneNames.split(',').map((g) => g.trim()).filter(Boolean) : [];
                    let constraintGene = genesForConstraint.find((g) => !isChromosomeLikeGeneSymbol(g)) || '';
                    if (!constraintGene && geneHintGlobal && !isChromosomeLikeGeneSymbol(geneHintGlobal)) constraintGene = geneHintGlobal;
                    appendGnomadConstraintSection(content, constraintGene, aiReviewExtras);
                }

                card.appendChild(content);
                cardsContainer.appendChild(card);

                // Async: query gnomAD v4 API (liftover done server-side), populate v4Section
                (async () => {
                    const showV4Msg = (msg) => {
                        v4Section.innerHTML = `<div style="font-size:0.82rem;color:#9ca3af;">${escapeHtml(msg)}</div>`;
                    };
                    // Indels arrive as "g.START_ENDdel"-style notation with no alleles;
                    // resolveVcfAlleles() reads them off the reference and left-aligns
                    // them, which is the representation gnomAD indexes by.
                    const alleles = await getResolvedVcfAlleles();
                    const chromCoord = alleles && alleles.chrom;
                    const pos37Coord = alleles && alleles.pos;
                    const refCoord = alleles && alleles.ref;
                    const altCoord = alleles && alleles.alt;
                    if (!chromCoord || !pos37Coord || !refCoord || !altCoord) {
                        // A codon-only resolution has a position but no alleles by
                        // definition; say so rather than implying a lookup problem.
                        v4Loading.textContent = codonOnlyResolutionGlobal
                            ? 'gnomAD v4.1: needs a specific allele — protein notation resolves only to the codon.'
                            : (mitochondrialVariant
                                ? 'gnomAD mitochondrial call set: insufficient coordinate data.'
                                : 'gnomAD v4.1: insufficient coordinate data.');
                        return;
                    }
                    if (mitochondrialVariant) {
                        // fetchGnomadV4 reads the mitochondrial call set for this
                        // chromosome; null means gnomAD could not be asked.
                        const mitochondrial = await fetchGnomadV4(chromCoord, pos37Coord, refCoord, altCoord);
                        if (mitochondrial) aiReviewExtras.gnomad_v4 = mitochondrial;
                        renderGnomadMitochondrial(v4Section, gnomadMitochondrialId(pos37Coord, refCoord, altCoord), mitochondrial);
                        return;
                    }
                    // The annotation usually already carries the GRCh38 start (or the
                    // GRCh38 toggle captured it from the input); handing it to the
                    // proxy avoids a liftover round-trip that can fail.
                    const knownPos38 = knownHg38Start(annotation, pos37Coord);
                    return fetchGnomadV4(chromCoord, pos37Coord, refCoord, altCoord, knownPos38).then((result) => {
                        // Drop sex-stratified (_XX/_XY) and 1000 Genomes (1KG:*)
                        // subpopulations from the populations arrays — matches the UI
                        // filter and avoids dumping ~100 redundant rows into the AI payload.
                        const condenseV4Populations = (src) => {
                            if (!src || !Array.isArray(src.populations)) return src;
                            const populations = src.populations.filter((p) => {
                                const id = String(p?.id || '').toUpperCase();
                                if (!id) return false;
                                if (/_XX$|_XY$/.test(id)) return false;
                                if (id.startsWith('1KG:')) return false;
                                return true;
                            });
                            return { ...src, populations };
                        };
                        const condensedV4 = (result && result.data)
                            ? {
                                ...result,
                                data: {
                                    ...result.data,
                                    genome: condenseV4Populations(result.data.genome),
                                    exome: condenseV4Populations(result.data.exome)
                                }
                            }
                            : result;
                        aiReviewExtras.gnomad_v4 = condensedV4;
                        if (!result) { showV4Msg('gnomAD v4.1 unavailable.'); return; }
                        const { status, data: v4data, grch38Id, message, detail } = result;
                        const grch37Id = `${chromCoord}-${pos37Coord}-${refCoord}-${altCoord}`;
                        if (status === 'liftover_unavailable') {
                            // Ensembl is down, not the variant's fault — say which,
                            // so "try again later" reads as real advice.
                            showV4Msg(`gnomAD v4.1 unavailable: the Ensembl liftover service is not responding, so ${chromCoord}:${pos37Coord} could not be converted to GRCh38. This is usually temporary — try again shortly.`);
                            return;
                        }
                        if (status === 'liftover_failed') {
                            showV4Msg(`GRCh37→GRCh38 liftover failed: ${chromCoord}:${pos37Coord} has no unambiguous GRCh38 equivalent.`);
                            return;
                        }
                        if (status === 'not_found') {
                            showV4Msg(`Not found in gnomAD v4.1 (queried: ${grch38Id || grch37Id}${grch38Id ? `, from GRCh37 ${grch37Id}` : ''}).`);
                            return;
                        }
                        if (status === 'api_error' || status === 'error') {
                            const detailSuffix = detail ? ` — ${detail}` : '';
                            showV4Msg(`gnomAD v4.1 error${grch38Id ? ` (${grch38Id})` : ''}: ${message || 'unknown'}${detailSuffix}`);
                            return;
                        }
                        // status === 'found'
                        v4Section.innerHTML = '';
                        // Summary rows for genome and exome
                        const renderV4Summary = (label, src) => {
                            if (!src || (src.af == null && src.ac == null)) return;
                            const row = document.createElement('div');
                            const af = (src.af != null && !isNaN(src.af)) ? `${(src.af * 100).toFixed(4)}%` : 'N/A';
                            const ac = src.ac != null ? src.ac : '—';
                            const an = src.an != null ? src.an : '—';
                            row.innerHTML = `<strong>${label} AF:</strong> ${af} <strong>AC/AN:</strong> ${ac}/${an}`;
                            v4Section.appendChild(row);
                        };
                        renderV4Summary('Exome', v4data.exome);
                        renderV4Summary('Genome', v4data.genome);
                        if (!v4data.exome && !v4data.genome) {
                            const noFreq = document.createElement('div');
                            noFreq.style.cssText = 'font-size:0.82rem;color:#9ca3af;';
                            noFreq.textContent = 'Variant found in gnomAD v4.1 but no frequency data.';
                            v4Section.appendChild(noFreq);
                        }
                        // v4 link
                        if (grch38Id) {
                            const v4Link = document.createElement('a');
                            v4Link.href = `https://gnomad.broadinstitute.org/variant/${grch38Id}?dataset=gnomad_r4`;
                            v4Link.target = '_blank';
                            v4Link.rel = 'noopener noreferrer';
                            v4Link.textContent = 'View on gnomAD (v4.1)';
                            v4Section.appendChild(v4Link);
                        }
                        // Population details
                        const v4Pops = [];
                        const collectV4Pops = (label, src) => {
                            if (!src || !Array.isArray(src.populations)) return;
                            src.populations.forEach((p) => {
                                const id = (p.id || '').toUpperCase();
                                // Skip sex-stratified subgroups (_XX/_XY) and 1000 Genomes subpopulations (1KG:*)
                                if (/_XX$|_XY$/.test(id) || id.startsWith('1KG:')) return;
                                if (p.af != null || p.ac != null) {
                                    // VariantPopulation has no af field — compute from ac/an
                                    const popAf = (p.ac != null && p.an > 0) ? p.ac / p.an : null;
                                    v4Pops.push({ dataset: label, id, af: popAf, ac: p.ac, an: p.an });
                                }
                            });
                        };
                        collectV4Pops('Exome', v4data.exome);
                        collectV4Pops('Genome', v4data.genome);
                        if (v4Pops.length > 0) {
                            const v4Details = document.createElement('details');
                            const v4Summary = document.createElement('summary');
                            v4Summary.textContent = 'v4.1 population details';
                            v4Details.appendChild(v4Summary);
                            const v4Table = document.createElement('table');
                            v4Table.style.width = '100%';
                            v4Table.style.borderCollapse = 'collapse';
                            const v4Thead = document.createElement('thead');
                            const v4HdrRow = document.createElement('tr');
                            ['Dataset','Population','AF','AC','AN'].forEach((text) => {
                                const th = document.createElement('th');
                                th.textContent = text;
                                th.style.textAlign = 'left';
                                th.style.padding = '0.25rem 0.5rem';
                                th.style.borderBottom = '1px solid #e0e0e0';
                                v4HdrRow.appendChild(th);
                            });
                            v4Thead.appendChild(v4HdrRow);
                            v4Table.appendChild(v4Thead);
                            const v4Tbody = document.createElement('tbody');
                            v4Pops.forEach((pd) => {
                                const tr = document.createElement('tr');
                                [pd.dataset, pd.id,
                                    (pd.af != null && !isNaN(pd.af)) ? `${(pd.af * 100).toFixed(4)}%` : '—',
                                    pd.ac != null ? pd.ac : '—',
                                    pd.an != null ? pd.an : '—'
                                ].forEach((val) => {
                                    const td = document.createElement('td');
                                    td.textContent = val;
                                    td.style.padding = '0.25rem 0.5rem';
                                    tr.appendChild(td);
                                });
                                v4Tbody.appendChild(tr);
                            });
                            v4Table.appendChild(v4Tbody);
                            v4Details.appendChild(scrollableTable(v4Table, { intoPadding: true }));
                            v4Section.appendChild(v4Details);
                        }
                    }).catch(() => {
                        showV4Msg('gnomAD v4.1 unavailable.');
                    });
                })().catch(() => {
                    v4Section.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">gnomAD v4.1 unavailable.</div>';
                });
            }
            // Card: Predictors
            {
                // Build a comprehensive summary of all functional predictions using emojis.
                const funcCat = detailsData.find(cat => cat.title === 'Functional Predictions');
                const items = funcCat ? funcCat.items : {};
                // Helper to classify a prediction string into an emoji
                const classify = (val, name) => {
                    if (!val) return '❔';
                    const s = String(val).toLowerCase();
                    // If value is numeric only, treat as unknown
                    if (/^\d+(\.\d+)?$/.test(s.trim())) return '❔';
                    // Special handling for MutationAssessor categories: H(high), M(medium), L(low), N(neutral)
                    if (name && name.toLowerCase() === 'mutationassessor') {
                        const m = s.match(/[a-z]/);
                        if (m) {
                            const c = m[0];
                            // High and medium scores are considered damaging/pathogenic
                            if (c === 'h' || c === 'm') return '💥';
                            // Low, benign and neutral are treated as benign
                            if (c === 'l' || c === 'b' || c === 'n') return '😇';
                            // Any other code is unknown
                            return '❔';
                        }
                    }
                    // Special handling for MutationTaster: A/D = disease causing (pathogenic), P/N = polymorphism/benign
                    if (name && name.toLowerCase().includes('mutationtaster')) {
                        // Extract the first letter code (a, d, p, n)
                        const m = s.match(/[adpn]/);
                        if (m) {
                            const c = m[0];
                            if (c === 'a' || c === 'd') return '💥';
                            if (c === 'p' || c === 'n') return '😇';
                        }
                        // If no letter code found, fall back to generic heuristics
                    }
                    // Special handling for AlphaMissense predictions.  The categories can be letters such as
                    // A (pathogenic), B (uncertain), C (benign) or the older P/B/U codes.  We interpret them as:
                    // A/P = pathogenic (💥), B = uncertain (⚠️), C = benign (😇), U or other codes = unknown (❔).
                    if (name && name.toLowerCase().includes('alphamissense')) {
                        const vals = s.split(/[,;\s]+/).filter(Boolean).map(v => v.toLowerCase());
                        // Pathogenic if any token begins with 'a' or 'p'
                        if (vals.some(v => v.startsWith('a') || v.startsWith('p'))) return '💥';
                        // Uncertain if any token begins with 'b'
                        if (vals.some(v => v.startsWith('b'))) return '⚠️';
                        // Benign if any token begins with 'c'
                        if (vals.some(v => v.startsWith('c'))) return '😇';
                        // Unknown or other codes
                        if (vals.some(v => v.startsWith('u'))) return '❔';
                        return '❔';
                    }
                    // Generic heuristics for other prediction descriptions
                    // Pathogenic: deleterious, damaging, harmful, or letter D (whole word)
                    if (/(deleterious|damaging|harmful|\bd\b)/.test(s)) return '💥';
                    // Intermediate: possibly/probably damaging or includes letter P
                    if (/(possibly|probably|intermediate|\bp\b)/.test(s)) return '⚠️';
                    // Benign or tolerated: benign, tolerated, low, neutral, or letters B/T/N
                    if (/(benign|tolerated|low|neutral|\bb\b|\bt\b|\bn\b)/.test(s)) return '😇';
                    return '❔';
                };
                const summaryParts = [];
                Object.entries(items).forEach(([name, val]) => {
                    // If the predictor value contains multiple comma-separated predictions (e.g. multiple transcripts),
                    // classify each component individually and join the resulting emojis.  Otherwise, classify the
                    // single value directly.  Deduplicate repeated emojis to avoid redundant icons.
                    let emojis = [];
                    const valStr = String(val);
                    // Split on commas or semicolons to detect multiple predictions. Trim whitespace around tokens.
                    const tokens = valStr.split(/[,;]+/).map(t => t.trim()).filter(Boolean);
                    if (tokens.length > 1) {
                        tokens.forEach(tok => {
                            // Ignore tokens that start with a non-letter (e.g. numeric scores)
                            if (!/^[A-Za-z]/.test(tok)) return;
                            // Extract the prediction code (first word) in case of extra data like scores in parentheses.
                            const code = tok.split(/\s+/)[0];
                            const emoji = classify(code, name);
                            emojis.push(emoji);
                        });
                    } else {
                        emojis.push(classify(val, name));
                    }
                    summaryParts.push(`<strong>${escapeHtml(name)}</strong>: ${emojis.join('/')}`);
                });
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'Predictors';
                applyCardTheme(card, 'Predictors');
                card.appendChild(title);
                const content = document.createElement('div');
                content.className = 'card-content';
                const summaryDiv = document.createElement('div');
                summaryDiv.className = 'predictor-summary';
                summaryDiv.innerHTML = summaryParts.join(' | ');
                content.appendChild(summaryDiv);
                // Add collapsible details if there are items
                if (Object.keys(items).length > 0) {
                    const detailsEl = document.createElement('details');
                    const summaryEl = document.createElement('summary');
                    summaryEl.textContent = 'Show details';
                    detailsEl.appendChild(summaryEl);
                    const list = document.createElement('ul');
                    Object.entries(items).forEach(([n, v]) => {
                        const li = document.createElement('li');
                        li.innerHTML = `<strong>${escapeHtml(n)}</strong>: ${escapeHtml(v)}`;
                        list.appendChild(li);
                    });
                    detailsEl.appendChild(list);
                    content.appendChild(detailsEl);
                }
                card.appendChild(content);
                cardsContainer.appendChild(card);
            }
            // Card: OncoKB
            {
                // Provide Oncogenicity classification from MyVariant if available
                const oncogenic = annotation.oncogenic || (annotation.oncokb && annotation.oncokb.oncogenic) || '';
                // Determine primary gene (first from geneNames)
                const gene = (geneNames || '').split(',')[0].trim();
                let variantLink = '';
                // Use genomic variant to construct hgvsg link if available
                if (gVariant && !codonOnlyResolutionGlobal) {
                    const m = String(gVariant).match(/^chr(\w+):g\.(.+)/);
                    if (m) {
                        const chrom = m[1];
                        const rest = m[2];
                        variantLink = `https://www.oncokb.org/hgvsg/${chrom}:g.${rest}`;
                    }
                }
                // Fallback: use gene and protein to construct gene/protein URL
                if (!variantLink && gene && protein) {
                    let prot = protein;
                    if (prot.includes(',')) prot = prot.split(',')[0];
                    prot = prot.replace(/\[|\]|'/g, '').trim();
                    prot = prot.replace(/^p\.?/i, '');
                    variantLink = `https://www.oncokb.org/gene/${gene}/${prot}`;
                }
                const geneLink = gene ? `https://www.oncokb.org/gene/${gene}` : '';
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'OncoKB';
                applyCardTheme(card, 'OncoKB');
                card.appendChild(title);
                const content = document.createElement('div');
                content.className = 'card-content';
                const sigSpan = document.createElement('span');
                sigSpan.innerHTML = `<strong>Oncogenicity:</strong> ${escapeHtml(oncogenic || 'N/A')}`;
                content.appendChild(sigSpan);
                // Append links
                if (variantLink) {
                    const linkEl = document.createElement('a');
                    linkEl.href = variantLink;
                    linkEl.target = '_blank';
                    linkEl.rel = 'noopener noreferrer';
                    linkEl.textContent = 'Variant Page';
                    content.appendChild(linkEl);
                }
                if (geneLink) {
                    const geneEl = document.createElement('a');
                    geneEl.href = geneLink;
                    geneEl.target = '_blank';
                    geneEl.rel = 'noopener noreferrer';
                    geneEl.textContent = 'Gene Page';
                    if (variantLink) content.appendChild(document.createTextNode(' '));
                    content.appendChild(geneEl);
                }
                card.appendChild(content);
                cardsContainer.appendChild(card);
            }
            // Card: COSMIC
            {
                // Build a COSMIC card showing detailed site counts and frequencies when available.
                const cosmicExt = detailsData.find(cat => cat.title === 'COSMIC (Extended)');
                const cosmicBase = detailsData.find(cat => cat.title === 'COSMIC');
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'COSMIC';
                applyCardTheme(card, 'COSMIC');
                card.appendChild(title);
                const content = document.createElement('div');
                content.className = 'card-content';
                if (cosmicExt) {
                    // Show all available metrics from the extended COSMIC annotation.
                    const items = cosmicExt.items;
                    // Total tumors summary
                    if (items['Total Tumors'] !== undefined) {
                        const span = document.createElement('span');
                        span.innerHTML = `<strong>Found in:</strong> ${escapeHtml(items['Total Tumors'])} tumor${items['Total Tumors'] === 1 ? '' : 's'}`;
                        content.appendChild(span);
                    }
                    // Frequency overall
                    if (items['Frequency (overall)']) {
                        const p = document.createElement('p');
                        p.innerHTML = `<strong>Frequency (overall):</strong> ${escapeHtml(items['Frequency (overall)'])}`;
                        content.appendChild(p);
                    }
                    // Find the key that starts with "Frequency in" (gene-specific frequency)
                    Object.keys(items).forEach(key => {
                        if (key.startsWith('Frequency in')) {
                            const p = document.createElement('p');
                            p.innerHTML = `<strong>${escapeHtml(key)}:</strong> ${escapeHtml(items[key])}`;
                            content.appendChild(p);
                        }
                    });
                    // Site counts: display within a collapsible details element if HTML is provided
                    if (items['Site Counts'] && typeof items['Site Counts'] === 'object' && items['Site Counts'].html) {
                        const detailsEl = document.createElement('details');
                        const summaryEl = document.createElement('summary');
                        summaryEl.textContent = 'Site counts';
                        detailsEl.appendChild(summaryEl);
                        const div = document.createElement('div');
                        div.innerHTML = items['Site Counts'].html;
                        detailsEl.appendChild(div);
                        content.appendChild(detailsEl);
                    }
                    // Omit the COSMIC gene page link, as external access now requires login.
                } else if (cosmicBase) {
                    // Fallback: use base COSMIC info (mutation frequency or count)
                    const items = cosmicBase.items;
                    if (items['Mutation Frequency'] !== undefined) {
                        const span = document.createElement('span');
                        span.innerHTML = `<strong>Mutation Frequency:</strong> ${escapeHtml(items['Mutation Frequency'])}`;
                        content.appendChild(span);
                    }
                    // Add any other COSMIC base items except those with html
                    Object.entries(items).forEach(([k,v]) => {
                        if (k === 'Mutation Frequency') return;
                        if (v && typeof v === 'object' && v.html) return;
                        const p = document.createElement('p');
                        p.innerHTML = `<strong>${escapeHtml(k)}:</strong> ${escapeHtml(v)}`;
                        content.appendChild(p);
                    });
                } else {
                    // No COSMIC annotation
                    const span = document.createElement('span');
                    span.textContent = 'No COSMIC data available.';
                    content.appendChild(span);
                }
                card.appendChild(content);
                cardsContainer.appendChild(card);
            }
            // Card: Cancer Prevalence (cBioPortal cohort frequency)
            {
                const genesForCbio = geneNames ? geneNames.split(',').map((g) => g.trim()).filter(Boolean) : [];
                let cbioGene = genesForCbio.find((g) => !isChromosomeLikeGeneSymbol(g)) || '';
                if (!cbioGene && geneHintGlobal && !isChromosomeLikeGeneSymbol(geneHintGlobal)) cbioGene = geneHintGlobal;
                createCbioportalCard({
                    container: cardsContainer,
                    gene: cbioGene,
                    proteinChange: protein || targetProtGlobal || '',
                    extras: aiReviewExtras
                });
            }
            const isTp53 = isTp53Gene(geneNames);
            const tp53Protein = protein || proteinSearchTerm(targetProtGlobal) || '';
            const tp53AlleleResolved = !codonOnlyResolutionGlobal && !nameShared;
            const typedCdna = splitTranscriptHgvs(query);
            const tp53Cdna = tp53AlleleResolved && selectedTranscript?.transcript && selectedTranscript?.cDNA
                ? `${selectedTranscript.transcript}:${selectedTranscript.cDNA}`
                : tp53AlleleResolved && /^NM_\d+\.\d+$/i.test(typedCdna.transcript) && /^c\./i.test(typedCdna.change)
                    ? `${typedCdna.transcript}:${typedCdna.change}` : '';
            const getTp53Record = () => isTp53 ? reuseLookupRequest(evidenceRequests, 'tp53', async () => {
                // The site's resolver supplies GRCh37 coordinates, including for an
                // input lifted from GRCh38. It leaves an unresolved protein name
                // without allele fields, even if the codon location is known.
                const alleles = tp53AlleleResolved ? await getResolvedVcfAlleles() : null;
                return fetchTp53MutationDatabase({
                    gene: 'TP53', protein: tp53Protein, cdna: tp53Cdna,
                    genomic: tp53AlleleResolved ? gVariant : '', assembly: 'GRCh37',
                    genomic_allele: alleles ? { assembly: 'GRCh37', chrom: alleles.chrom, pos: alleles.pos, ref: alleles.ref, alt: alleles.alt } : null,
                    debug: true
                });
            }) : Promise.resolve(null);
            if (isTp53) {
                const card = document.createElement('div');
                card.className = 'card';
                const title = document.createElement('h3');
                title.textContent = 'TP53 Database';
                applyCardTheme(card, 'TP53 Database');
                const content = document.createElement('div');
                content.className = 'card-content';
                const label = tp53Protein || tp53Cdna || gVariant;
                if (label) appendEvidenceText(content, label, 'evidence-heading');
                const links = document.createElement('div');
                links.className = 'evidence-links';
                appendEvidenceLink(links, 'TP53 Database ↗', 'https://tp53.cancer.gov/');
                appendEvidenceLink(links, 'Search by gene variant ↗', 'https://tp53.cancer.gov/search_gene_by_mut');
                content.appendChild(links);
                const evidence = document.createElement('div');
                appendEvidenceText(evidence, 'Loading TP53 MutationView…');
                content.appendChild(evidence);
                card.append(title, content);
                cardsContainer.appendChild(card);
                getTp53Record().then(data => {
                    if (!isCurrentSearch()) return;
                    evidence.replaceChildren();
                    if (data) appendTp53Results(evidence, data);
                }).catch(error => {
                    if (isCurrentSearch()) evidence.textContent = 'TP53 MutationView unavailable.';
                    console.warn('TP53 API error', error);
                });
            }
            let aiReviewGene = '';
            let aiReviewSearchVariantTerm = '';
            let aiReviewCdna = '';
            let aiReviewProtein = '';

            const getAiReviewVariantCoordinates = async () => {
                const tuple = buildVariantCoordinateTuple(rawInput, gVariant);
                const vcfData = annotation && annotation.vcf;
                if (tuple) {
                    // Prefer reference-resolved alleles so indels carry a usable
                    // ref/alt into the gnomAD/SpliceAI parts of the AI payload.
                    const alleles = await getResolvedVcfAlleles();
                    if (alleles && alleles.ref && alleles.alt) {
                        return { chrom: alleles.chrom, pos37: alleles.pos, ref: alleles.ref, alt: alleles.alt };
                    }
                    const fromRecord = tupleVcfAlleles(tuple, vcfData);
                    return {
                        chrom: tuple.chrom.replace(/^chr/i, ''),
                        pos37: fromRecord ? fromRecord.pos : tuple.pos,
                        ref: fromRecord ? fromRecord.ref : null,
                        alt: fromRecord ? fromRecord.alt : null
                    };
                }
                const hg19 = annotation?.hg19 || annotation?.dbsnp?.hg19;
                const chrom = annotation?.chrom || annotation?.cadd?.chrom || annotation?.dbsnp?.chrom;
                const ref = (vcfData && String(vcfData.ref || '').toUpperCase()) || null;
                const alt = (vcfData && String(vcfData.alt || '').toUpperCase()) || null;
                if (hg19?.start !== undefined && chrom) {
                    return { chrom: String(chrom).replace(/^chr/i, ''), pos37: String(hg19.start), ref, alt };
                }
                return { chrom: null, pos37: null, ref, alt };
            };

            const loadClinvarPublications = () => reuseLookupRequest(evidenceRequests, 'clinvar-publications', async () => {
                const term = [aiReviewGene, aiReviewSearchVariantTerm].filter(Boolean).join(' ');
                const variantQuery = aiReviewSearchVariantTerm ? { gene: aiReviewGene, variant: aiReviewSearchVariantTerm } : null;
                const [search, clinvar] = await Promise.allSettled([loadPubmedSearch(term, 5, variantQuery), getClinvarRecord()]);
                if (!isCurrentSearch()) return { search: null, cited: null };
                const ranked = search.status === 'fulfilled' ? { query: term, ...search.value } : { error: search.reason?.message || String(search.reason) };
                if (search.status === 'rejected' || clinvar.status === 'rejected') evidenceRequests.delete('clinvar-publications');
                if (clinvar.status === 'rejected' || !Array.isArray(clinvar.value?.submissions)) {
                    return { search: ranked, cited: null };
                }
                const loadPmids = ids => reuseLookupRequest(evidenceRequests, `pmids:${ids.join(',')}`,
                    () => requestPubmed(new URLSearchParams({ pmids: ids.join(',') })));
                return combineClinvarPublications(clinvar.value, ranked, loadPmids, isCurrentSearch);
            });

            const fetchAiReviewSupplementalContext = async () => {
                const coords = await getAiReviewVariantCoordinates();
                const pubmedTerm = [aiReviewGene, aiReviewSearchVariantTerm].filter(Boolean).join(' ');
                const pubmedTumorTerm = tumorType ? [aiReviewGene, tumorType].filter(Boolean).join(' ') : '';
                const pubmedVariantTumorTerm = (tumorType && aiReviewSearchVariantTerm)
                    ? [aiReviewGene, aiReviewSearchVariantTerm, tumorType].filter(Boolean).join(' ')
                    : '';
                // Prefer card-cached results when available. The cards fetch the same
                // data on render; re-fetching everything on every "Run AI review" click
                // re-hammers rate-limited upstreams (NCBI eutils above all — when efetch
                // trips the limit the proxy returns articles with EMPTY abstracts, so the
                // AI payload used to miss abstracts the cards already had) and adds
                // seconds of latency per run. `cachedOr` reuses what a card stored in
                // aiReviewExtras and only fetches when the card's data is absent/errored.
                const cachedOr = (key, isValid, fetcher) => {
                    const cached = aiReviewExtras[key];
                    if (cached != null && isValid(cached)) return Promise.resolve(cached);
                    return fetcher();
                };
                const supplementalPubmedSearch = (term, variantQuery = null) => loadPubmedSearch(term, 5, variantQuery)
                    .then(data => ({ query: term, ...data }));
                const aiPubmedVariantQuery = aiReviewSearchVariantTerm
                    ? { gene: aiReviewGene, variant: aiReviewSearchVariantTerm }
                    : null;
                const spliceApiVariant = buildSpliceAiApiVariant(rawInput, gVariant, annotation, await getResolvedVcfAlleles());
                const supplemental = { ...aiReviewExtras };
                const tasks = [
                    ['clinvar_variant_record', getClinvarRecord()],
                    ['literature', loadClinvarPublications()],
                    ['nearby_clinvar_variants', coords.chrom && coords.pos37 ? fetchClinvarRegionVariants(coords.chrom, coords.pos37, 5).then(r => ({
                        note: 'ClinVar variants within ±5bp of the queried position. The queried variant itself may appear here if it has its own ClinVar entry. Do not use these neighboring variants\' classifications as the classification for the queried variant.',
                        window_bp: 5,
                        variants: r.variants
                    })) : Promise.resolve({ note: 'ClinVar variants within ±5bp of the queried position.', window_bp: 5, variants: [] })],
                    ['civic_api', cachedOr('civic_api',
                        (c) => typeof c === 'object' && !c.error,
                        () => (aiReviewGene ? fetchCivicApiData(aiReviewGene, aiReviewProtein) : Promise.resolve(null)))],
                    ['gnomad_v4', cachedOr('gnomad_v4',
                        (c) => typeof c === 'object' && Boolean(c.status),
                        () => (coords.chrom && coords.pos37 && coords.ref && coords.alt ? fetchGnomadV4(coords.chrom, coords.pos37, coords.ref, coords.alt, knownHg38Start(annotation, coords.pos37)) : Promise.resolve(null)))],
                    ['spliceai_lookup', cachedOr('spliceai_lookup',
                        (c) => typeof c === 'object' && !c.error && Boolean(c.data),
                        () => (spliceApiVariant ? fetchSpliceAiPrediction(spliceApiVariant, { hg: '37', distance: 500, mask: 0, bc: 'basic' }) : Promise.resolve(null)))],
                    ['pubmed_tumor_type', pubmedTumorTerm && pubmedTumorTerm !== pubmedTerm ? supplementalPubmedSearch(pubmedTumorTerm) : Promise.resolve(null)],
                    ['pubmed_variant_tumor_type', pubmedVariantTumorTerm
                        && pubmedVariantTumorTerm !== pubmedTerm
                        && pubmedVariantTumorTerm !== pubmedTumorTerm
                        ? supplementalPubmedSearch(pubmedVariantTumorTerm,
                            aiPubmedVariantQuery ? { ...aiPubmedVariantQuery, extra: tumorType } : null)
                        : Promise.resolve(null)],
                    // The openFDA card stores the same payload shape under `openfda`;
                    // reuse it rather than re-paging up to 10 requests of label text.
                    ['openfda_drug_labels', cachedOr('openfda',
                        (c) => Array.isArray(c.results),
                        () => (aiReviewGene ? fetchOpenFdaDrugLabels(aiReviewGene).catch(() => null) : Promise.resolve(null)))],
                    ['bbkb_biomarker_therapies', cachedOr('bbkb_biomarker_therapies',
                        (c) => Array.isArray(c.results),
                        () => (aiReviewGene ? fetchBbkbBiomarkerTherapies(aiReviewGene).catch(() => ({ total_matched: 0, returned: 0, results: [] })) : Promise.resolve(null)))],
                    ['tp53_mutation_database', getTp53Record()]
                ];
                const settled = await Promise.allSettled(tasks.map(([, promise]) => promise));
                settled.forEach((result, idx) => {
                    const key = tasks[idx][0];
                    supplemental[key] = result.status === 'fulfilled'
                        ? result.value
                        : { error: result.reason?.message || String(result.reason || 'Unavailable') };
                });
                const { literature } = supplemental;
                delete supplemental.literature;
                supplemental.pubmed = literature.search || (literature.error ? { error: literature.error } : null);
                supplemental.clinvar_cited_publications = literature.cited || null;
                // The openFDA card's copy (spread in as `openfda`) would duplicate
                // `openfda_drug_labels` byte-for-byte — for drug-rich genes that is the
                // dominant part of the payload, doubled. Keep the one canonical key.
                if (supplemental.openfda_drug_labels && supplemental.openfda) delete supplemental.openfda;
                // Replace raw SpliceAI payload with compact summary (top 5 transcripts by delta score)
                if (supplemental.spliceai_lookup && !supplemental.spliceai_lookup.error) {
                    const spliceSummary = getSpliceAiScoreSummary(supplemental.spliceai_lookup);
                    const topTranscripts = (spliceSummary.transcripts || [])
                        .filter(t => t.best !== null)
                        .sort((a, b) => (b.best?.value ?? 0) - (a.best?.value ?? 0))
                        .slice(0, 5);
                    supplemental.spliceai_lookup = { best: spliceSummary.best, top_transcripts: topTranscripts };
                }
                // Drop sex-stratified (_XX/_XY) and 1000 Genomes (1KG:*) subpopulations
                // from gnomAD v4 populations — matches the UI filter and avoids dumping
                // ~100 redundant rows into the AI payload.
                if (supplemental.gnomad_v4?.data) {
                    const condenseV4Populations = (src) => {
                        if (!src || !Array.isArray(src.populations)) return src;
                        const populations = src.populations.filter((p) => {
                            const id = String(p?.id || '').toUpperCase();
                            if (!id) return false;
                            if (/_XX$|_XY$/.test(id)) return false;
                            if (id.startsWith('1KG:')) return false;
                            return true;
                        });
                        return { ...src, populations };
                    };
                    supplemental.gnomad_v4 = {
                        ...supplemental.gnomad_v4,
                        data: {
                            ...supplemental.gnomad_v4.data,
                            genome: condenseV4Populations(supplemental.gnomad_v4.data.genome),
                            exome: condenseV4Populations(supplemental.gnomad_v4.data.exome)
                        }
                    };
                }
                // Strip the `debug` field (dataset fetch attempts, sample column listings, etc.)
                // from the TP53 mutation database response — only useful for the local Debug pane.
                if (supplemental.tp53_mutation_database && typeof supplemental.tp53_mutation_database === 'object' && supplemental.tp53_mutation_database.debug) {
                    const { debug: _tp53Debug, ...tp53Rest } = supplemental.tp53_mutation_database;
                    supplemental.tp53_mutation_database = tp53Rest;
                }
                // Strip gene.variants.nodes from CiViC response — all variant names, not relevant for the matched variant
                if (supplemental.civic_api?.gene?.variants?.nodes) {
                    supplemental.civic_api = {
                        ...supplemental.civic_api,
                        gene: {
                            ...supplemental.civic_api.gene,
                            variants: { totalCount: supplemental.civic_api.gene.variants.totalCount }
                        }
                    };
                }
                supplemental.lookup_coordinates = coords;
                supplemental.spliceai_variant = spliceApiVariant;
                supplemental.pubmed_query = pubmedTerm;
                supplemental.clinvar_variant_id = clinvarVariantId;
                return supplemental;
            };

            // Card: Search
            {
                // The short protein name to search by ("V600E"; "Q1756fs" for a frameshift).
                // Prefer the protein change extracted from the user's query (targetProtGlobal,
                // uppercase triple codes plus position, e.g. VAL600GLU), falling back to the
                // selected transcript's protein string.
                const protSingle = proteinSearchTerm(targetProtGlobal) || proteinSearchTerm(protein);
                // If protein notation is unavailable, fall back to canonical cDNA for search queries.
                const normalizeCdnaSearchTerm = (value) => {
                    if (!value) return '';
                    const raw = String(value).trim();
                    const noHtml = raw.replace(/<[^>]+>/g, '');
                    const first = noHtml.split(',')[0].trim();
                    const fromColon = first.includes(':') ? first.split(':').slice(1).join(':').trim() : first;
                    const m = fromColon.match(/c\.[^\s,;]+/i);
                    return m ? m[0] : (fromColon.startsWith('c.') ? fromColon : '');
                };
                const normalizeProteinSearchTerm = (value) => {
                    if (!value) return '';
                    const raw = String(value).trim();
                    const noHtml = raw.replace(/<[^>]+>/g, '');
                    const first = noHtml.split(',')[0].trim();
                    const fromColon = first.includes(':') ? first.split(':').slice(1).join(':').trim() : first;
                    const m = fromColon.match(/p\.[^\s,;]+/i);
                    if (m) return m[0];
                    return /^p\./i.test(fromColon) ? fromColon : '';
                };
                let protSearch = normalizeProteinSearchTerm(protein);
                if (!protSearch && transcriptsList && transcriptsList.length > 0) {
                    const canonicalTx = transcriptsList.find(t => t.canonical) || transcriptsList[0];
                    protSearch = normalizeProteinSearchTerm(canonicalTx?.protein || '');
                    if (!protSearch) {
                        const firstTxWithProt = transcriptsList.find(t => t.protein);
                        protSearch = normalizeProteinSearchTerm(firstTxWithProt?.protein || '');
                    }
                }

                let cdnaSearch = '';
                if (transcriptsList && transcriptsList.length > 0) {
                    const canonicalTx = transcriptsList.find(t => t.canonical) || transcriptsList[0];
                    cdnaSearch = normalizeCdnaSearchTerm(canonicalTx?.cDNA || '');
                }
                if (!cdnaSearch && annotation?.hgvsc) {
                    const h = Array.isArray(annotation.hgvsc) ? annotation.hgvsc[0] : annotation.hgvsc;
                    cdnaSearch = normalizeCdnaSearchTerm(h);
                }
                if (!cdnaSearch && cDNAHTML) {
                    cdnaSearch = normalizeCdnaSearchTerm(cDNAHTML);
                }
                const searchVariantTerm = protSingle || protSearch || cdnaSearch;

                const genes = geneNames ? geneNames.split(',').map(g => g.trim()).filter(Boolean) : [];
                let firstGene = genes.find(g => !isChromosomeLikeGeneSymbol(g)) || genes[0] || '';
                if ((!firstGene || isChromosomeLikeGeneSymbol(firstGene)) && geneHintGlobal) {
                    firstGene = geneHintGlobal;
                }
                aiReviewGene = firstGene;
                aiReviewSearchVariantTerm = searchVariantTerm;
                aiReviewCdna = cdnaSearch;
                aiReviewProtein = protSearch || protSingle || protein;
                const pathQuery = encodeURIComponent(`pathogenicity of ${firstGene} ${searchVariantTerm}`.trim());
                const clinicalQuery = encodeURIComponent(`clinical significance of ${firstGene} ${searchVariantTerm}`.trim());
                const pathUrl = `https://www.google.com/search?q=${pathQuery}`;
                const clinicalUrl = `https://www.google.com/search?q=${clinicalQuery}`;
                const spliceTuple = buildVariantCoordinateTuple(rawInput, gVariant);
                // Recover REF/ALT (and their position) from annotation.vcf where the
                // HGVS notation does not spell them out.
                const spliceAlleles = tupleVcfAlleles(spliceTuple, annotation && annotation.vcf);
                const spliceRef = spliceAlleles ? spliceAlleles.ref : null;
                const spliceAlt = spliceAlleles ? spliceAlleles.alt : null;
                const spliceVariantText = spliceAlleles ? `${spliceTuple.chrom} ${spliceAlleles.pos} ${spliceRef} ${spliceAlt}` : '';
                // SpliceAI lookup defaults to hg38 when hg is omitted. Most MyVariant coordinates
                // we surface in this app are hg19/GRCh37, so explicitly request hg=37.
                const buildSpliceAiPageUrl = (variantText) => (variantText
                    ? `https://spliceailookup.broadinstitute.org/#variant=${encodeURIComponent(variantText)}&hg=37`
                    : 'https://spliceailookup.broadinstitute.org/#hg=37');
                const spliceAiUrl = buildSpliceAiPageUrl(spliceVariantText);

                const card = document.createElement('div');
                card.className = 'card';
                const titleEl = document.createElement('h3');
                titleEl.textContent = 'Search';
                applyCardTheme(card, 'Search');
                card.appendChild(titleEl);
                const content = document.createElement('div');
                content.className = 'card-content';
                const span = document.createElement('span');
                span.innerHTML = `<a href="${pathUrl}" target="_blank" rel="noopener noreferrer">Pathogenicity 🔍</a> | <a href="${clinicalUrl}" target="_blank" rel="noopener noreferrer">Clinical 🔍</a>`;
                content.appendChild(span);
                card.appendChild(content);
                cardsContainer.appendChild(card);

                const spliceCard = document.createElement('div');
                spliceCard.className = 'card';
                const spliceTitle = document.createElement('h3');
                spliceTitle.textContent = 'SpliceAI';
                applyCardTheme(spliceCard, 'SpliceAI');
                spliceCard.appendChild(spliceTitle);
                const spliceContent = document.createElement('div');
                spliceContent.className = 'card-content';
                const spliceLinkLine = document.createElement('span');
                spliceLinkLine.innerHTML = `<a href="${spliceAiUrl}" target="_blank" rel="noopener noreferrer">Open SpliceAI lookup 🔍</a>`;
                spliceContent.appendChild(spliceLinkLine);
                let spliceApiVariant = buildSpliceAiApiVariant(rawInput, gVariant, annotation);
                const spliceHint = document.createElement('span');
                spliceHint.style.fontSize = '0.85rem';
                spliceHint.style.color = '#4a5f73';
                spliceHint.textContent = spliceVariantText
                    ? `SpliceAI query: ${spliceVariantText}`
                    : 'Resolving genomic alleles for the SpliceAI query…';
                spliceContent.appendChild(spliceHint);
                const spliceResultsDiv = document.createElement('div');
                spliceResultsDiv.style.cssText = 'margin-top:0.45rem;';
                const showSpliceLoading = () => {
                    spliceResultsDiv.innerHTML = '';
                    const loading = document.createElement('div');
                    loading.style.cssText = 'font-size:0.82rem;color:#6b7280;font-style:italic;';
                    loading.textContent = 'Loading SpliceAI scores…';
                    spliceResultsDiv.appendChild(loading);
                };
                if (spliceApiVariant) showSpliceLoading();
                spliceContent.appendChild(spliceResultsDiv);
                spliceCard.appendChild(spliceContent);
                cardsContainer.appendChild(spliceCard);

                // Indels reach here with no ref/alt in their notation. Resolve them off
                // the reference so the SpliceAI query — and the deep link — work for
                // anything more complex than a substitution.
                const spliceReady = getResolvedVcfAlleles().then((alleles) => {
                    // (A row that was not left-aligned is asked about left-aligned,
                    // as it is everywhere else: see leftAlignedRowAlleles.)
                    if ((spliceApiVariant && !(alleles && alleles.asTyped)) || !alleles) {
                        if (!spliceApiVariant && !spliceVariantText) {
                            spliceHint.textContent = 'No chr/pos/ref/alt tuple could be resolved; opening SpliceAI home page.';
                        }
                        return;
                    }
                    const resolvedText = `chr${alleles.chrom} ${alleles.pos} ${alleles.ref} ${alleles.alt}`;
                    spliceApiVariant = buildSpliceAiApiVariant(rawInput, gVariant, annotation, alleles);
                    spliceHint.textContent = `SpliceAI query: ${resolvedText}`;
                    spliceLinkLine.innerHTML = `<a href="${buildSpliceAiPageUrl(resolvedText)}" target="_blank" rel="noopener noreferrer">Open SpliceAI lookup 🔍</a>`;
                    if (spliceApiVariant) showSpliceLoading();
                });

                spliceReady.then(() => {
                    if (!spliceApiVariant) return;
                    return fetchSpliceAiPrediction(spliceApiVariant, { hg: '37', distance: 500, mask: 0, bc: 'basic' }).then((spliceData) => {
                        aiReviewExtras.spliceai_lookup = spliceData;
                        spliceResultsDiv.innerHTML = '';
                        const data = spliceData?.data || {};
                        if (data.error) {
                            const errEl = document.createElement('div');
                            errEl.style.cssText = 'font-size:0.82rem;color:#9ca3af;';
                            errEl.textContent = `SpliceAI: ${data.error}`;
                            spliceResultsDiv.appendChild(errEl);
                            return;
                        }
                        const summary = getSpliceAiScoreSummary(spliceData);
                        if (!summary.transcripts.length) {
                            spliceResultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">No SpliceAI scores returned.</div>';
                            return;
                        }
                        if (summary.best) {
                            const bestEl = document.createElement('div');
                            bestEl.style.cssText = 'font-size:0.86rem;margin-bottom:4px;';
                            const pct = (summary.best.value * 100).toFixed(1);
                            bestEl.innerHTML = `<strong>Max delta score:</strong> ${summary.best.value.toFixed(3)} (${pct}%) ${escapeHtml(summary.best.label)}${summary.best.position !== null ? ` at ${escapeHtml(String(summary.best.position))}` : ''}${summary.best.transcript ? ` · ${escapeHtml(summary.best.transcript)}` : ''}`;
                            spliceResultsDiv.appendChild(bestEl);
                        }
                        const tableWrapper = document.createElement('div');
                        tableWrapper.style.cssText = 'overflow-x:auto;margin-top:4px;';
                        const table = document.createElement('table');
                        table.style.cssText = 'min-width:100%;border-collapse:collapse;font-size:0.8rem;white-space:nowrap;';
                        const thead = document.createElement('thead');
                        const hrow = document.createElement('tr');
                        ['Transcript', 'Gene', 'AG', 'AL', 'DG', 'DL'].forEach((h) => {
                            const th = document.createElement('th');
                            th.textContent = h;
                            th.style.cssText = 'text-align:left;padding:2px 5px;border-bottom:1px solid #e5e7eb;';
                            hrow.appendChild(th);
                        });
                        thead.appendChild(hrow);
                        table.appendChild(thead);
                        const tbody = document.createElement('tbody');
                        summary.transcripts.slice(0, 5).forEach((row) => {
                            const tr = document.createElement('tr');
                            const values = [
                                row.transcript || '—',
                                row.gene || '—',
                                ...['AG', 'AL', 'DG', 'DL'].map((label) => {
                                    const d = row.deltas.find(item => item.label === label);
                                    return d && d.value !== null ? d.value.toFixed(3) : '—';
                                })
                            ];
                            values.forEach((val) => {
                                const td = document.createElement('td');
                                td.textContent = val;
                                td.style.cssText = 'padding:2px 5px;border-bottom:1px solid #f3f4f6;vertical-align:top;';
                                tr.appendChild(td);
                            });
                            tbody.appendChild(tr);
                        });
                        table.appendChild(tbody);
                        tableWrapper.appendChild(table);
                        spliceResultsDiv.appendChild(tableWrapper);
                        const note = document.createElement('div');
                        note.style.cssText = 'font-size:0.75rem;color:#9ca3af;margin-top:4px;';
                        note.textContent = 'Source: Broad SpliceAI Lookup API (hg19/GRCh37, distance 500, raw scores). Scores ≥0.2 may suggest splicing impact; verify before clinical use.';
                        spliceResultsDiv.appendChild(note);
                    }).catch((err) => {
                        aiReviewExtras.spliceai_lookup = { error: err.message || 'SpliceAI unavailable', variant: spliceApiVariant };
                        spliceResultsDiv.innerHTML = '<div style="font-size:0.82rem;color:#9ca3af;">SpliceAI scores unavailable.</div>';
                    });
                });

                // Card: PubMed
                {
                    const pmSearchTerm = [firstGene, searchVariantTerm].filter(Boolean).join(' ');
                    const pmTumorSearchTerm = tumorType ? [firstGene, tumorType].filter(Boolean).join(' ') : '';
                    const pmVariantTumorSearchTerm = (tumorType && searchVariantTerm)
                        ? [firstGene, searchVariantTerm, tumorType].filter(Boolean).join(' ')
                        : '';
                    // Variant tabs go through LitVar2 (all nomenclature spellings)
                    // with the term search as automatic fallback; the tumor-only
                    // tab stays a plain term search.
                    const pmVariantQuery = searchVariantTerm
                        ? { gene: firstGene, variant: searchVariantTerm }
                        : null;
                    const pmTabs = [{ label: 'Gene + Variant', term: pmSearchTerm, extraKey: 'pubmed', variantQuery: pmVariantQuery }];
                    if (pmTumorSearchTerm && pmSearchTerm !== pmTumorSearchTerm) {
                        pmTabs.push({ label: 'Gene + Tumor Type', term: pmTumorSearchTerm, extraKey: 'pubmed_tumor_type' });
                        if (pmVariantTumorSearchTerm
                            && pmVariantTumorSearchTerm !== pmSearchTerm
                            && pmVariantTumorSearchTerm !== pmTumorSearchTerm) {
                            pmTabs.push({
                                label: 'Gene + Variant + Tumor Type',
                                term: pmVariantTumorSearchTerm,
                                extraKey: 'pubmed_variant_tumor_type',
                                variantQuery: pmVariantQuery ? { ...pmVariantQuery, extra: tumorType } : null
                            });
                        }
                    }
                    createPubmedCard({ container: cardsContainer, tabs: pmTabs, extras: aiReviewExtras,
                        loadSearch: loadPubmedSearch, loadClinvarPublications, isCurrentSearch });
                }

                // Card: FDA-Approved Drugs (by gene)
                createFdaDrugsCard({ container: cardsContainer, gene: firstGene, extras: aiReviewExtras, cardCache: cardDataCache });

                // Card: Clinical Trials
                createClinicalTrialsCard({ container: cardsContainer, gene: firstGene, tumorType, cardCache: cardDataCache });
            }
            // Card: Guidelines
            createGuidelinesCard({
                container: cardsContainer,
                tumorType,
                getGene: () => aiReviewGene || (geneNames ? geneNames.split(',')[0].trim() : ''),
                extras: aiReviewExtras
            });

            // Optional AI review card (manual trigger; sends current annotation context to OpenRouter via backend proxy).
            createAiReviewCard({
                container: cardsContainer,
                idSuffix: '',
                introText: 'Send the retrieved variant data to OpenRouter for a structured draft interpretation. No request is sent until you click Run AI review.',
                loadingText: 'Gathering FDA, trial, and annotation context for AI review…',
                isCurrentSearch,
                buildContext: async (userNotes) => {
                    // Reuse what the cards already fetched; fall back to a fresh fetch
                    // only when a card's data never arrived (or errored).
                    const fdaPromise = Array.isArray(cardDataCache.fda_companion_diagnostics_records)
                        ? Promise.resolve(cardDataCache.fda_companion_diagnostics_records)
                        : (aiReviewGene ? fetchFdaCompanionDiagnostics(aiReviewGene).catch(() => []) : Promise.resolve([]));
                    const bbkbPromise = (aiReviewExtras.bbkb_biomarker_therapies && Array.isArray(aiReviewExtras.bbkb_biomarker_therapies.results))
                        ? Promise.resolve(aiReviewExtras.bbkb_biomarker_therapies)
                        : (aiReviewGene ? fetchBbkbBiomarkerTherapies(aiReviewGene).catch(() => ({ total_matched: 0, returned: 0, results: [] })) : Promise.resolve(null));
                    const trialsPromise = (cardDataCache.clinical_trials && Array.isArray(cardDataCache.clinical_trials.studies))
                        ? Promise.resolve(cardDataCache.clinical_trials)
                        : (aiReviewGene ? fetchClinicalTrials(aiReviewGene, tumorType).catch(() => ({ total: 0, studies: [] })) : Promise.resolve({ total: 0, studies: [] }));
                    const [fdaRecords, bbkbTherapies, clinicalTrialData, supplementalContext] = await Promise.all([
                        fdaPromise,
                        bbkbPromise,
                        trialsPromise,
                        fetchAiReviewSupplementalContext().catch((err) => ({ error: err.message || 'Supplemental context unavailable' }))
                    ]);
                    // Cap the openFDA record count (the dominant payload for drug-rich genes)
                    // on the shallow supplemental copy, keeping each record's full text and
                    // leaving the on-screen card data intact. supplementalContext is fresh per run.
                    if (supplementalContext && typeof supplementalContext === 'object') {
                        if (supplementalContext.openfda_drug_labels) supplementalContext.openfda_drug_labels = condenseOpenFdaForAi(supplementalContext.openfda_drug_labels);
                        if (supplementalContext.openfda) supplementalContext.openfda = condenseOpenFdaForAi(supplementalContext.openfda);
                    }
                    return {
                        submitted_variant: rawInput,
                        normalized_genomic_variant: gVariant,
                        tumor_type: tumorType,
                        user_notes: userNotes || undefined,
                        gene: aiReviewGene,
                        genes: geneNames,
                        selected_variant_term: aiReviewSearchVariantTerm,
                        cdna: aiReviewCdna,
                        protein: aiReviewProtein,
                        summary_rows: summaryRows,
                        details: detailsData,
                        transcripts: transcriptsList,
                        fda_companion_diagnostics_records: fdaRecords,
                        bbkb_biomarker_therapies: bbkbTherapies,
                        clinical_trials: clinicalTrialData,
                        supplemental_card_data: supplementalContext,
                        myvariant_annotation: (() => {
                            if (!annotation) return null;
                            const { clinvar, civic, gnomad_exome, dbsnp } = annotation;
                            // Use dedicated API results when available; fall back to myvariant.info
                            // only when the dedicated call failed or returned no data.
                            const clinvarOk = supplementalContext?.clinvar_variant_record && !supplementalContext.clinvar_variant_record.error;
                            const civicOk = supplementalContext?.civic_api?.gene != null;
                            const gnomadOk = supplementalContext?.gnomad_v4?.status === 'found';
                            const trimmed = {};
                            if (!clinvarOk && clinvar) trimmed.clinvar = clinvar;
                            if (!civicOk && civic) trimmed.civic = civic;
                            if (!gnomadOk && gnomad_exome) trimmed.gnomad_exome = gnomad_exome;
                            if (dbsnp) {
                                // Drop noisy fields that don't help variant interpretation:
                                // - gene.rnas: ~15 transcript entries that all report the reference
                                //   SPDI (e.g. c.818=), not the variant itself.
                                // - citations: bare PMID list with no titles/abstracts.
                                const { citations: _dbsnpCitations, gene: dbsnpGene, ...dbsnpRest } = dbsnp;
                                let trimmedGene = dbsnpGene;
                                if (dbsnpGene && typeof dbsnpGene === 'object') {
                                    const { rnas: _dbsnpRnas, ...geneRest } = dbsnpGene;
                                    trimmedGene = geneRest;
                                }
                                trimmed.dbsnp = trimmedGene !== undefined
                                    ? { ...dbsnpRest, gene: trimmedGene }
                                    : dbsnpRest;
                            }
                            return Object.keys(trimmed).length > 0 ? trimmed : null;
                        })(),
                        // (Ensembl's own answer only: see ensemblRecoderAnswer.)
                        ensembl_recoder: (typeof recoderData !== 'undefined' ? ensemblRecoderAnswer(recoderData) : null)
                            || (lastRecoderResult.query === query ? ensemblRecoderAnswer(lastRecoderResult.data) : null)
                    };
                }
            });

            // Show cards and hide legacy tables for a cleaner view
            cardsContainer.classList.remove('hidden');
            summaryTable.classList.add('hidden');
            detailsContainer.classList.add('hidden');
            // Raw output and result section visibility
            rawOutput.textContent = JSON.stringify(annotation, null, 2);
            // Populate Ensembl output with the raw variant recoder response — or say
            // what stood in for it. If neither exists (e.g. recoder failed), clear it.
            ensemblOutput.textContent = recoderPaneText(typeof recoderData !== 'undefined' ? recoderData : null,
                lastRecoderResult.query === query ? lastRecoderResult.data : null);
            resultSection.classList.remove('hidden');
        } catch (err) {
            // A stale run's failure must not overwrite the status/progress panel
            // of a newer search that is already underway.
            if (!isCurrentSearch()) {
                console.error(err);
                return;
            }
            // A name that would not resolve may be one ClinVar lists the variant
            // under (see resolveClinvarOtherName). Asked once, and not when the
            // lookup failed because a service was down: then the name may be fine.
            if (!renamed && typedName && (namesAhead || (!otherNameAsked && !err.upstreamOutage))) {
                const { known, told } = await (namesAhead || consultOtherNames());
                namesAhead = null;
                if (!isCurrentSearch()) return;
                if (known) return runLookup(null, forOtherName(known));
                // What ClinVar lists is said only where ClinVar said it (see
                // resolveClinvarOtherName): not after a list cut short, and not
                // on an answer that came without the names.
                otherNamesSettledNothing(known, told);
                if (err.unreadableName && told.outcome === 'none') {
                    err.message += ` ClinVar lists no ${typedName.gene} variant under that name either.`;
                } else if (err.unreadableName && told.outcome === 'several') {
                    err.message += ` ClinVar lists ${told.matches} ${typedName.gene} variants under that name, so it does not say which is meant: `
                        + `${told.candidates.slice(0, 4).map(v => v.hgvs).join(', ')}${told.candidates.length > 4 ? ', …' : ''}.`;
                }
            }
            // Logged only now: a name ClinVar knew the variant by is not an error.
            console.error(err);
            statusEl.textContent = 'Error: ' + err.message;
            LookupProgress.finish('fail', err.upstreamOutage ? 'Upstream service unavailable' : 'Lookup failed');
        }
    };
    form.addEventListener('submit', (e) => runLookup(e));

    // Auto-run lookup when the page is opened with ?variant=<value> and/or ?tumorType=<value>.
    // This allows direct linking from external tools while preserving the existing normalization/search logic.
    const initialVariant = getVariantFromUrl();
    const initialTumorType = getTumorTypeFromUrl();
    if (initialTumorType && initialTumorType.trim() && tumorTypeInput) {
        tumorTypeInput.value = initialTumorType.trim();
    }
    if (grch38Toggle && getGrch38FromUrl()) {
        grch38Toggle.checked = true;
    }
    if (initialVariant && initialVariant.trim()) {
        input.value = initialVariant.trim();
        if (typeof form.requestSubmit === 'function') {
            form.requestSubmit();
        } else {
            form.dispatchEvent(new Event('submit', { cancelable: true, bubbles: true }));
        }
    }
};
if (typeof document !== 'undefined') {
    document.addEventListener('DOMContentLoaded', initVariantSearchUi);
}

// ── Node test exports ───────────────────────────────────────────────────────
// script.js stays a single classic <script> for the browser — no build step,
// one file to copy to Hostinger, and `export` statements would be a
// SyntaxError in a classic script — but Node parses it fine as a module, so
// the pure helpers are stashed on globalThis for the test suite to pick up
// after `await import('../script.js')`. Guarded on the Node runtime itself —
// not on `window`, which several tests stub before importing — so the block is
// inert in the browser and the tests exercise the REAL implementations
// instead of copied-verbatim snapshots that drift.
if (typeof process !== 'undefined' && process.versions && process.versions.node) {
    globalThis.__variantSearchHelpers = {
        // fetch plumbing
        RETRYABLE_HTTP_STATUS, isRetryableFetchError, describeUpstreamFailure, makeFetchWithRetry,
        API_TIMEOUT_MS, fetchVariantRecoder,
        // backend base-URL resolution
        DEFAULT_BACKEND_API_BASE_URL, PRODUCTION_VERCEL_HOST, trimTrailingSlash,
        isVercelPreviewHost, getBackendApiBaseUrl, getConfiguredApiEndpoint,
        // genomic coordinates, assemblies, SPDI
        GRCH37_NC_VERSIONS, assemblyFromNcAccession, splitGenomicHgvsPositions, ncGenomicToChr,
        minimalSpdiForms, parseGenomicHgvs, buildVariantCoordinateTuple, buildGenomicHgvsFromVep,
        reverseComplementSeq, vcfAllelesFromGenomicHgvs, leftNormalizeVcfAlleles,
        convertSpdiToMyVariant, convertHgvsgToMyVariant, recoderHostsFor,
        // the mitochondrial genome
        isMitochondrialAccession, mitochondrialToChr, withoutUnusableBlocks, normalizedGenomicId,
        isMitochondrialChromosome, gnomadMitochondrialId, gnomadMitochondrialUrl, fetchGnomadMitochondrial,
        resolveGeneSymbolFromVep, provablyDifferentAlleles, netLengthChange, leftAlignedVcfBlock,
        clinicalTranscriptsFromReport, fetchClinicalTranscripts, chooseNameReading, nameReadingNote, clinvarNamedTranscript,
        transcriptsNamingChange, selectTranscriptForQuery, unknownTranscriptVersion,
        getHitGenesUpper, buildSummary,
        // reference bases the input states; allele identity across spellings
        statedReferenceBases, verifyStatedReference,
        applyGenomicHgvsToReference, sameGenomicAllele, compareGenomicAlleles,
        // MyVariant ids versus ClinVar's own HGVS; which hit a name means
        clinvarGenomicAllele, recordFoundThroughClinvar, reconcileClinvarAllele, variantNameRank,
        // one allele under several MyVariant ids
        indelPlacements, siblingIdCandidates, blocksForAllele, gatherAlleleRecords, fetchMyVariantRecords,
        describeSiblingBlocks, tupleVcfAlleles, buildGnomadVariantUrl, buildSpliceAiApiVariant,
        // coordinate-row parsing
        isDnaAllele, isChromToken, splitCoordinateRow, looksLikeCoordinateRow,
        parseCoordinateRow, coordinateRowToGenomicHgvs,
        // protein notation
        tripleToSingle, aaThreeToSingle, aaSingleToThree, convertProteinBodyToSingle,
        formatProteinDisplayWithSingleLetter, parseProteinResidueRange,
        // ClinVar matching + display
        complementBase, normalizeCdnaForMatch, findExactClinvarRegionMatch,
        parseProteinChange, sameProteinChange, proteinSearchTerm, normalizeProteinSubstitution, clinvarReviewStars, groupClinvarSubmissions,
        isSingleBaseChange, typedResidueX, proteinNameReading, distinctAlleleSpellings, maneSelectForLabel, rankAllelesOnRecord,
        settledNameAlternatives, recoderRespelling, codingIndelSize, namesakesGivenRows,
        proteinSubstitutionAlleles, proteinResidueQuery, recoderShapedFromAlleles, translationForProteinName, fetchStandardEnsemblTranscripts,
        ensemblRecoderAnswer, recoderPaneText, allelesNotAskedAbout, fetchProteinSubstitutionAlleles,
        nomenclatureRefusal, refusedNameError, nameUnknownToEnsembl, geneGivenBesideCoordinates,
        answerFromEither, fetchVepHgvsHg19, fetchVepFrom, ensemblArchiveNote, mapGrch38GenomicToGrch37, namesEnsemblTranscript, archiveRowReliable,
        fetchGrch37ReferenceSequence, fetchUcscReferenceSequence, ucscHg19Chromosome,
        recoderAlleleNamesProtein, gnomadMitochondrialGroups, leftAlignedRowAlleles, resolveVcfAlleles, inFrameIndel, leftAlignedSpelling, vepSpellingFor, withoutUncheckedProteinNames,
        reverseStrandRowsFrom, uncheckedVepSpelling,
        parseClinvarEventKind, getQueryAffectedSpan,
        isTruncatingClinvarVariant, isSynonymousClinvarVariant,
        getClinvarEffectiveClassification, getPathogenicityColor,
        mapVariantToResidueSpan,
        // Allele identity and transcript-bound annotations
        hitMatchesVariantQuery, selectMyVariantHit, rankMyVariantHits, rankRsidAlleles, queryMyVariantById,
        settledWithin,
        selectRecoderAlleles, recoderTranscriptsForGenomic, assertResolvedVariantIdentity, fetchMyVariant,
        transcriptsFromRecoderAllele, transcriptsFromVep, buildTranscriptDisplay,
        maneSelectAccessions, markManeTranscripts, fetchManeSelectAccessions, geneSymbolCodingName,
        clinvarNamingTranscript, fetchClinvarNamingTranscript, standardTranscriptForGene, codingSubstitutionNotShown,
        variantNameKey, variantNameKeys, clinvarSearchTextForName, parseClinvarTitle, clinvarVariantNamed, clinvarVariantsNamed,
        clinvarVariantsDescribed, resolveClinvarOtherName, otherNameOutcomeText, otherNameNote, CLINVAR_NAME_SEARCH_SIZE,
        referenceBaseRejection, transcriptsWithReferenceBase,
        buildCanonicalFromAnnotation, selectCanonicalTranscript, transcriptEffect,
        geneMapTranscript, geneMapVariantLocus, geneMapProteinSpan, geneMapIntronJunction, geneMapDomains, geneMapGeometry,
        // HTML/URL escaping
        escapeHtml, safeUrl,
        // AI review: ClinGen/CGC/VICC oncogenicity evidence table and scale
        ONCOGENICITY_STRENGTH_POINTS, ONCOGENICITY_TABLE_COLUMNS, ONCOGENICITY_TABLE_ROWS,
        ONCOGENICITY_TABLE_CRITERIA, ONCOGENICITY_SCALE_BANDS,
        oncogenicityPointsText, oncogenicityPointsLabel, oncogenicityScalePosition, oncogenicityBandFor,
        oncogenicityDisagreementText, buildOncogenicityEvidence, renderAiReview,
        // AI review: the request, its deadline, and what a run reports
        fetchAiReview, aiReviewClock, aiReviewDuration, aiReviewRunSummary,
        showAiReviewProgress, AI_REVIEW_SERVER_BUDGET_MS,
        // cBioPortal: one protein change looked for in every study
        CBIOPORTAL_ALL_STUDIES, cbioportalCatalogFrom, planCbioportalRequests,
        newCbioportalTally, tallyCbioportalRows, summariseCbioportalTally,
        searchCbioportalAllStudies, countCbioportalCancerTypes, evenlySpaced,
        CBIOPORTAL_STUDY, cbioportalPanelGenesFrom, cbioportalProfiledSamples,
        cbioportalAllStudiesForAi, renderCbioportalAllStudies, createCbioportalCard,
        // openFDA label filtering
        findOpenFdaNegationSpans, openFdaGeneOnlyInNegativeContext,
        openFdaSynonymsFor, openFdaWordSpans, openFdaGeneAppearsAsWord,
        openFdaRecordExclusionReason
    };
}
