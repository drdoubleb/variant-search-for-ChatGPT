/*
 * Tests for how api/ai-review.js handles OpenRouter responses that are not clean
 * JSON. These all used to surface to the user as a raw parser message —
 * "Expected ',' or ']' after array element in JSON at position 4348" — which reads
 * like a prompt bug but is actually the model running out of output tokens.
 *
 * The budget matters because max_tokens is shared with REASONING tokens on
 * reasoning models: a model that thinks for 1500 tokens had only 1500 left for the
 * answer under the old 3000 cap, so the JSON stopped mid-array (or came back empty
 * when reasoning consumed all of it).
 *
 * The second half covers the wait itself: a review that takes longer than
 * TIMING.heartbeatMs has its response started and kept alive with whitespace,
 * so the status can no longer carry the outcome and a failure travels in the
 * body; and a wait that ends without an answer (this site's time limit, a
 * broken connection, an error OpenRouter reports inside a 200) says which.
 *
 * Run with: node tests/ai-review-response.test.js
 */

import handler, { TIMING } from '../api/ai-review.js';

let passed = 0;
let failed = 0;
function check(name, cond) {
    if (cond) { passed++; } else { failed++; console.error(`FAIL: ${name}`); }
}

// `code`/`body` record the helpers Vercel adds (res.status().json()); `statusCode`,
// `writes` and `ended` record the plain Node response the keep-alive path uses.
const mkRes = () => ({
    code: 0, body: null, headers: {}, statusCode: 0, writes: [], ended: null,
    setHeader(k, v) { this.headers[k] = v; },
    status(c) { this.code = c; return this; },
    json(b) { this.body = b; return this; },
    write(chunk) { this.writes.push(String(chunk)); return true; },
    end(chunk) { this.ended = chunk === undefined ? '' : String(chunk); return this; }
});

// BYO-key so the call skips Turnstile and the rate limiter.
const mkReq = () => ({
    method: 'POST',
    headers: { origin: 'https://drdoubleb.com' },
    body: {
        model: 'openai/gpt-6-luna',
        openrouter_api_key: 'sk-or-v1-0123456789abcdef0123',
        context: { gene: 'PTEN', submitted_variant: 'p.His123Asp' }
    }
});

async function callWith(payload, tumorType) {
    const realFetch = global.fetch;
    global.fetch = async () => ({ ok: true, status: 200, text: async () => JSON.stringify(payload) });
    try {
        const res = mkRes();
        const req = mkReq();
        if (tumorType) req.body.context.tumor_type = tumorType;
        await handler(req, res);
        return res;
    } finally {
        global.fetch = realFetch;
    }
}

// Cut off right after an object inside an array — the exact shape that produced
// "Expected ',' or ']' after array element" in the wild.
const CUTOFF = '{"pathogenicity":"Likely Pathogenic","amp_tier":"Tier IA","fda_approved_therapies":[{"drug":"capivasertib"}';

// A truncated generation is reported as a token-budget problem, not a parse error.
const truncated = await callWith({ choices: [{ finish_reason: 'length', message: { content: CUTOFF } }] });
check('truncated response returns 502', truncated.code === 502);
check('truncated response blames the token budget', /ran out of output tokens/.test(truncated.body.error));
check('truncated response does not leak a parser message', !/Expected ',' or '\]'/.test(truncated.body.error));
check('truncated response reports the cap in detail', /max_tokens=/.test(truncated.body.detail || ''));

// OpenRouter reports some models' cutoff only in native_finish_reason.
const nativeTrunc = await callWith({ choices: [{ native_finish_reason: 'length', message: { content: CUTOFF } }] });
check('native_finish_reason=length is also caught', /ran out of output tokens/.test(nativeTrunc.body.error));

// Reasoning consumed the whole budget, leaving no content.
const empty = await callWith({ choices: [{ finish_reason: 'stop', message: { content: '' } }] });
check('empty content returns 502', empty.code === 502);
check('empty content mentions internal reasoning', /internal reasoning/.test(empty.body.error));

// Model ignored the format and wrote prose.
const prose = await callWith({ choices: [{ finish_reason: 'stop', message: { content: 'PTEN H123D is likely pathogenic.' } }] });
check('prose response returns 502', prose.code === 502);
check('prose response is actionable', /text instead of JSON/.test(prose.body.error));

// Malformed JSON without a truncation flag still gets a readable message.
const malformed = await callWith({ choices: [{ finish_reason: 'stop', message: { content: CUTOFF } }] });
check('malformed response returns 502', malformed.code === 502);
check('malformed response is readable', /incomplete or malformed/.test(malformed.body.error));
check('malformed response does not leak a parser message', !/position \d+/.test(malformed.body.error));

// The happy path still works, including JSON wrapped in stray prose.
const mockGermline = { germline_pathogenicity: { classification: 'Pathogenic', condition: 'Example syndrome', rationale: 'Germline fixture' } };
const mockReview = {
    ...mockGermline,
    somatic_oncogenicity: { classification: 'Likely oncogenic', rationale: 'Somatic fixture' },
    clinical_significance: { status: 'assessed', tumor_type: 'Example tumor', tier: 'Tier III', evidence_level: null, rationale: 'Clinical evidence fixture' }
};
const wrapped = review => ({ choices: [{ finish_reason: 'stop', message: { content: JSON.stringify(review) } }] });
const ok = await callWith(wrapped(mockReview), 'Example tumor');
check('valid JSON returns 200', ok.code === 200);
check('the germline and somatic assessments stay independent', ok.body.review.pathogenicity === 'Pathogenic'
    && ok.body.review.germline_pathogenicity.condition === 'Example syndrome'
    && ok.body.review.somatic_oncogenicity.classification === 'Likely oncogenic');
check('an oncogenic finding can have Tier III clinical significance', ok.body.review.clinical_significance.tier === 'Tier III'
    && ok.body.review.amp_tier === 'Tier III');

const fenced = await callWith({ choices: [{ finish_reason: 'stop', message: { content: 'Here you go:\n```json\n{"germline_pathogenicity":{"classification":"Benign"}}\n```' } }] });
check('JSON wrapped in prose/fences is recovered', fenced.code === 200 && fenced.body.review.pathogenicity === 'Benign');

const noTumor = await callWith(wrapped({ ...mockReview, amp_tier: 'Tier IA' }));
check('a missing tumor type suppresses even a supplied model tier', noTumor.body.review.clinical_significance.status === 'insufficient_disease_context'
    && noTumor.body.review.clinical_significance.tier === null && noTumor.body.review.amp_tier === 'Insufficient disease context');
const otherTumor = await callWith(wrapped(mockReview), 'Different tumor');
check('a model assessment for a different tumor stays unassigned', otherTumor.body.review.clinical_significance.tier === null);
const one = { ...mockReview, clinical_significance: { ...mockReview.clinical_significance, tier: 'Tier I', evidence_level: 'A' } };
const supported = await callWith(wrapped(one), 'Example tumor');
check('a supported tier keeps its evidence level and compatibility field', supported.body.review.clinical_significance.tier === 'Tier I'
    && supported.body.review.amp_tier === 'Tier IA');
one.clinical_significance.evidence_level = 'D';
const incompatible = await callWith(wrapped(one), 'Example tumor');
check('incompatible tier and evidence level stay unassigned', incompatible.body.review.clinical_significance.status === 'insufficient_evidence'
    && incompatible.body.review.clinical_significance.tier === null);

// ── An error OpenRouter reports inside a 200 ────────────────────────────────
// It answers 200 once a provider accepts the request, so a provider that then
// times out or disconnects is an error in the body. Read as a completion that
// has no content, and so it used to be blamed on the model's reasoning budget.
const bodyError = await callWith({ error: { code: 504, message: 'The provider did not respond within the allowed time.' } });
check('an error in a 200 body returns 502', bodyError.code === 502);
check('an error in a 200 body is reported as OpenRouter failing', bodyError.body.error === 'OpenRouter request failed');
check('an error in a 200 body keeps the provider message and code',
    bodyError.body.detail === 'The provider did not respond within the allowed time. (code 504)');
const choiceError = await callWith({ choices: [{ finish_reason: 'error', message: { content: '{"germline' }, error: { code: 502, message: 'Provider disconnected' } }] });
check('an error on the choice is reported the same way', choiceError.code === 502
    && choiceError.body.error === 'OpenRouter request failed' && choiceError.body.detail === 'Provider disconnected (code 502)');
check('an error on the choice is not blamed on reasoning', !/internal reasoning|malformed/.test(JSON.stringify(choiceError.body)));

// ── The wait for the model ──────────────────────────────────────────────────
const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));
const realTiming = { ...TIMING };

// The model takes `delayMs`; the wait ends early if the handler stops waiting.
async function callSlowly(delayMs, payload, timing, prepare = () => {}) {
    const realFetch = global.fetch;
    const realWarn = console.warn;
    const warnings = [];
    console.warn = (...args) => warnings.push(args.join(' '));
    Object.assign(TIMING, timing);
    global.fetch = (url, { signal }) => new Promise((resolve, reject) => {
        const answer = setTimeout(() => resolve({ ok: true, status: 200, text: async () => JSON.stringify(payload) }), delayMs);
        signal.addEventListener('abort', () => {
            clearTimeout(answer);
            reject(new DOMException('This operation was aborted', 'AbortError'));
        });
    });
    try {
        const res = mkRes();
        prepare(res);
        const req = mkReq();
        req.body.context.tumor_type = 'Example tumor';
        await handler(req, res);
        res.warnings = warnings;
        return res;
    } finally {
        global.fetch = realFetch;
        console.warn = realWarn;
        Object.assign(TIMING, realTiming);
    }
}
// What the client reads: the heartbeats, then whatever the response ended with.
const streamedBody = res => JSON.parse(res.writes.join('') + res.ended);

// A review that outlasts the heartbeat interval: the response is started and
// kept alive, and the review follows as the end of the same JSON document.
const slow = await callSlowly(400, wrapped(mockReview), { heartbeatMs: 20 });
check('a slow review starts its response with status 200', slow.statusCode === 200 && slow.code === 0);
check('a slow review is kept alive with whitespace only', slow.writes.length >= 3 && slow.writes.every(chunk => chunk === '\n'));
check('a slow review declares JSON and asks not to be buffered',
    /^application\/json/.test(slow.headers['Content-Type']) && /no-transform/.test(slow.headers['Cache-Control']));
check('a slow review is delivered after the heartbeats, as one JSON document',
    slow.body === null && streamedBody(slow).review.somatic_oncogenicity.classification === 'Likely oncogenic'
    && streamedBody(slow).model === 'openai/gpt-6-luna');
const beats = slow.writes.length;
await sleep(90);
check('the heartbeat stops once the review is sent', slow.writes.length === beats);

// A failure that arrives after the first heartbeat cannot change the status any
// more, so it is the body of the 200.
const slowFailure = await callSlowly(80, { choices: [{ finish_reason: 'length', message: { content: CUTOFF } }] }, { heartbeatMs: 30 });
check('a late failure cannot change the status', slowFailure.statusCode === 200 && slowFailure.code === 0);
check('a late failure travels in the body', /ran out of output tokens/.test(streamedBody(slowFailure).error)
    && /max_tokens=/.test(streamedBody(slowFailure).detail));
// ...and is logged, since the status in the platform's logs no longer shows it.
check('a late failure is logged', slowFailure.warnings.length === 1 && /502 reported in a 200 body: The model ran out/.test(slowFailure.warnings[0]));
check('a late success is not logged', slow.warnings.length === 0);

// A heartbeat that cannot be written is given up; the review is not.
const noWrites = await callSlowly(110, wrapped(mockReview), { heartbeatMs: 30 }, (res) => {
    res.write = () => { throw new Error('write after end'); };
});
check('a heartbeat that fails does not cost the review', streamedBody(noWrites).review.pathogenicity === 'Pathogenic');
check('a heartbeat that fails is not tried again', noWrites.warnings.length === 1 && /heartbeat failed: write after end/.test(noWrites.warnings[0]));

// A review that is back before the first heartbeat is sent the ordinary way.
const quick = await callSlowly(20, wrapped(mockReview), { heartbeatMs: 500 });
check('a quick review writes no heartbeat', quick.code === 200 && quick.writes.length === 0 && quick.ended === null
    && quick.body.review.pathogenicity === 'Pathogenic');

// The model is still working when this site's budget for it runs out.
const overBudget = await callSlowly(5000, wrapped(mockReview), { heartbeatMs: 30, upstreamBudgetMs: 100 });
check('a model over budget is stopped at the budget', overBudget.statusCode === 200 && overBudget.writes.length >= 1);
check('a model over budget is reported as this site\'s time limit', /time limit for a review \(\d+ seconds\) ran out/.test(streamedBody(overBudget).error)
    && /faster model/.test(streamedBody(overBudget).error));
const overBudgetQuick = await callSlowly(5000, wrapped(mockReview), { heartbeatMs: 5000, upstreamBudgetMs: 40 });
check('a time limit reached before the first heartbeat is a 502', overBudgetQuick.code === 502
    && /time limit for a review/.test(overBudgetQuick.body.error) && overBudgetQuick.writes.length === 0);

// The connection to OpenRouter breaks: Node reports "fetch failed" before the
// headers and "terminated" in the body, with the reason on `cause`.
async function callFailing(error) {
    const realFetch = global.fetch;
    global.fetch = async () => { throw error; };
    try {
        const res = mkRes();
        await handler(mkReq(), res);
        return res;
    } finally {
        global.fetch = realFetch;
    }
}
const dropped = await callFailing(new TypeError('terminated', { cause: Object.assign(new Error('other side closed'), { code: 'UND_ERR_SOCKET' }) }));
check('a dropped connection returns 502', dropped.code === 502);
check('a dropped connection says what happened, when and why',
    /connection to OpenRouter was lost after \d+ seconds.*\(UND_ERR_SOCKET\)/.test(dropped.body.error));
const unreachable = await callFailing(new TypeError('fetch failed'));
check('a failed connection without a cause is still explained', /connection to OpenRouter was lost/.test(unreachable.body.error)
    && !/\(\)/.test(unreachable.body.error));
const other = await callFailing(new Error('Something else'));
check('any other failure keeps its own message', other.code === 502 && other.body.error === 'Something else');

console.log(`\nAI-review response tests: ${passed} passed, ${failed} failed`);
if (failed > 0) process.exit(1);
