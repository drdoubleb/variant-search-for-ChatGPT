/*
 * The AI review request, end to end: the page's own fetchAiReview (script.js)
 * against the real handler (api/ai-review.js) over a real local connection,
 * with only OpenRouter replaced.
 *
 * A review waits on a language model and can take minutes. The page used to
 * give up after 60 s while the server was allowed 300 s, so a review that
 * needed longer was reported as "Request timed out after 60000ms" while the
 * server went on to finish it — and to pay for it. An earlier fix raised the
 * server's limit and left the page's alone. So:
 *
 *   - the three limits are checked against each other: the model's budget is
 *     under the function's maxDuration, and the page waits longer than both;
 *   - a review that outlasts the heartbeat interval arrives whole, behind the
 *     whitespace that kept the connection alive;
 *   - the page's deadline covers the body, not only the headers, which on a
 *     long review arrive minutes before the review does;
 *   - a failure that can no longer be a status code is read from the body;
 *   - a run can be cancelled, and each way of failing says what happened.
 *
 * Run with: node tests/ai-review-request.test.js
 */

import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { parseHTML } from 'linkedom';
import handler, { TIMING } from '../api/ai-review.js';
import { serveHandlers } from './support/api-server.js';

await import('../script.js');
const {
    API_TIMEOUT_MS, AI_REVIEW_SERVER_BUDGET_MS, fetchAiReview,
    aiReviewClock, aiReviewDuration, aiReviewRunSummary, showAiReviewProgress
} = globalThis.__variantSearchHelpers;

let passed = 0;
function check(name, fn) {
    return Promise.resolve().then(fn).then(() => { passed++; }, (err) => {
        console.error(`FAIL: ${name}\n${err && err.stack ? err.stack : err}`);
        process.exitCode = 1;
    });
}
const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

// ── The three limits ────────────────────────────────────────────────────────
await check('the model budget, the function limit and the page deadline are in order', () => {
    const maxDurationMs = JSON.parse(readFileSync(new URL('../vercel.json', import.meta.url), 'utf8'))
        .functions['api/ai-review.js'].maxDuration * 1000;
    // The handler stops waiting before the platform stops the handler...
    assert.ok(TIMING.upstreamBudgetMs < maxDurationMs, 'the model budget must end before maxDuration');
    assert.ok(maxDurationMs - TIMING.upstreamBudgetMs >= 5000, 'with time left to send the answer');
    // ...and the page is still listening when either of them answers.
    assert.ok(API_TIMEOUT_MS.aiReview > maxDurationMs, 'the page must wait longer than maxDuration');
    // The page tells the reader the server's budget: one number, kept in two files.
    assert.equal(AI_REVIEW_SERVER_BUDGET_MS, TIMING.upstreamBudgetMs);
    // A connection that carries nothing is liable to be dropped after about a
    // minute, so several heartbeats must fit into that.
    assert.ok(TIMING.heartbeatMs <= 20000);
    // Building the copy-prompt calls no model and keeps its short deadline.
    assert.ok(API_TIMEOUT_MS.aiReviewPrompt <= 60000);
});

// ── The page against the real handler ───────────────────────────────────────
const review = {
    germline_pathogenicity: { classification: 'Pathogenic', condition: 'Example syndrome', rationale: 'Germline fixture' },
    somatic_oncogenicity: { classification: 'Likely oncogenic', rationale: 'Somatic fixture' }
};
const completion = content => ({
    choices: [{ finish_reason: 'stop', message: { content } }],
    usage: { prompt_tokens: 212340, completion_tokens: 5120, completion_tokens_details: { reasoning_tokens: 3200 } }
});

// OpenRouter's stand-in: answers `model.payload` after `model.delayMs`, and
// stops when the handler stops waiting for it. `model.answered` counts its
// answers; `model.answerNow()` ends a wait that a test has finished with, so
// that no handler is left waiting when the next test starts.
const model = { delayMs: 0, payload: completion(JSON.stringify(review)), answered: 0, waiting: new Set(), answerNow() { [...this.waiting].forEach(answer => answer()); } };
const realFetch = globalThis.fetch;
globalThis.fetch = (url, options = {}) => {
    if (!String(url).startsWith('https://openrouter.ai/')) return realFetch(url, options);
    return new Promise((resolve, reject) => {
        const answer = () => {
            clearTimeout(timer);
            model.waiting.delete(answer);
            model.answered += 1;
            resolve(Response.json(model.payload));
        };
        const timer = setTimeout(answer, model.delayMs);
        model.waiting.add(answer);
        options.signal.addEventListener('abort', () => {
            clearTimeout(timer);
            model.waiting.delete(answer);
            reject(new DOMException('This operation was aborted', 'AbortError'));
        });
    });
};
// The handler has sent its answer and the connection is done with.
const settled = async () => { while (model.waiting.size) await sleep(5); await sleep(20); };

const server = await serveHandlers({
    '/api/ai-review': handler,
    // A response that is started and kept alive, then ends with nothing in it:
    // what is left of a review whose function was stopped part-way.
    '/api/cut-short': async (req, res) => {
        res.statusCode = 200;
        res.setHeader('Content-Type', 'application/json; charset=utf-8');
        res.write('\n');
        await sleep(40);
        res.end('\n');
    },
    // The platform's own answer when a function runs past maxDuration.
    '/api/platform-timeout': (req, res) => {
        res.statusCode = 504;
        res.setHeader('Content-Type', 'text/plain');
        res.end('An error occurred with your deployment\n\nFUNCTION_INVOCATION_TIMEOUT\n');
    },
    '/api/broken': (req, res) => {
        res.statusCode = 500;
        res.setHeader('Content-Type', 'text/html');
        res.end('<h1>Internal Server Error</h1>');
    }
});
const endpoint = path => `${server.url}${path}`;
globalThis.window = { AI_REVIEW_API_ENDPOINT: endpoint('/api/ai-review') };

const realTiming = { ...TIMING };
const realDeadline = API_TIMEOUT_MS.aiReview;
const context = { gene: 'PTEN', submitted_variant: 'p.His123Asp' };
// A caller's own key, so the request skips Turnstile and the rate limiter.
const ownKey = { apiKey: 'sk-or-v1-0123456789abcdef0123' };
const ask = (extra = {}) => fetchAiReview(context, 'openai/gpt-5-nano', { ...ownKey, ...extra });
const realWarn = console.warn;
console.warn = () => {};   // the handler logs the failures it has to send in a 200 body

try {
    await check('a review that outlasts the heartbeat arrives whole', async () => {
        Object.assign(TIMING, { heartbeatMs: 30 });
        Object.assign(model, { delayMs: 200, payload: completion(JSON.stringify(review)) });
        const data = await ask();
        assert.equal(data.model, 'openai/gpt-5-nano');
        assert.equal(data.review.somatic_oncogenicity.classification, 'Likely oncogenic');
        assert.equal(data.usage.prompt_tokens, 212340);
        assert.equal(data.used_user_key, true);
    });

    await check('the connection carries the heartbeats while the model works', async () => {
        Object.assign(TIMING, { heartbeatMs: 30 });
        Object.assign(model, { delayMs: 1000, payload: completion(JSON.stringify(review)) });
        const answeredBefore = model.answered;
        const res = await realFetch(endpoint('/api/ai-review'), {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ model: 'openai/gpt-5-nano', context, openrouter_api_key: ownKey.apiKey })
        });
        // The response starts while the model is still working...
        assert.equal(model.answered, answeredBefore, 'the headers must not wait for the model');
        assert.equal(res.status, 200);
        assert.match(res.headers.get('content-type'), /^application\/json/);
        assert.equal(res.headers.get('access-control-allow-origin'), '*');
        const reader = res.body.getReader();
        const first = await reader.read();
        assert.equal(model.answered, answeredBefore, 'the first byte must not wait for the model');
        assert.equal(new TextDecoder().decode(first.value).trim(), '');
        // ...and what follows the whitespace is the whole answer, as one document.
        let text = new TextDecoder().decode(first.value);
        for (let part = await reader.read(); !part.done; part = await reader.read()) text += new TextDecoder().decode(part.value);
        assert.match(text, /^\n{2,}\{/);
        assert.equal(JSON.parse(text).review.pathogenicity, 'Pathogenic');
    });

    await check('a review that is back before the first heartbeat keeps its status code', async () => {
        Object.assign(TIMING, { heartbeatMs: 5000 });
        Object.assign(model, { delayMs: 10, payload: { choices: [{ finish_reason: 'length', message: { content: '{"germline' } }] } });
        const res = await realFetch(endpoint('/api/ai-review'), {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ model: 'openai/gpt-5-nano', context, openrouter_api_key: ownKey.apiKey })
        });
        assert.equal(res.status, 502);
        assert.match((await res.json()).error, /ran out of output tokens/);
        await assert.rejects(ask(), err => err.kind === 'server' && /ran out of output tokens.*: finish_reason=length/.test(err.message));
    });

    await check('a failure after the first heartbeat is read from the body of the 200', async () => {
        Object.assign(TIMING, { heartbeatMs: 30 });
        Object.assign(model, { delayMs: 120, payload: { choices: [{ finish_reason: 'length', message: { content: '{"germline' } }] } });
        await assert.rejects(ask(), err => err.kind === 'server' && /ran out of output tokens.*: finish_reason=length/.test(err.message));
    });

    await check('the model running out of this site\'s budget is reported as that', async () => {
        Object.assign(TIMING, { heartbeatMs: 30, upstreamBudgetMs: 150 });
        Object.assign(model, { delayMs: 5000 });
        await assert.rejects(ask(), err => err.kind === 'server' && /time limit for a review .* ran out/.test(err.message)
            && /faster model/.test(err.message) && /Copy prompt/.test(err.message));
    });

    await check('the page\'s deadline covers the body, not only the headers', async () => {
        // The headers arrive with the first heartbeat, long before the deadline.
        // A deadline that ended there would leave this request waiting until
        // the model answered or the server gave up on it, 30 s from now.
        Object.assign(TIMING, { heartbeatMs: 30, upstreamBudgetMs: 30000 });
        Object.assign(model, { delayMs: 30000 });
        API_TIMEOUT_MS.aiReview = 200;
        const answeredBefore = model.answered;
        await assert.rejects(ask(), err => err.kind === 'timeout' && /No answer after/.test(err.message));
        assert.equal(model.answered, answeredBefore, 'the deadline, not the model, must end the wait');
        API_TIMEOUT_MS.aiReview = realDeadline;
        model.answerNow();
        await settled();
    });

    await check('a run can be cancelled while the model is working', async () => {
        Object.assign(TIMING, { heartbeatMs: 30, upstreamBudgetMs: 30000 });
        Object.assign(model, { delayMs: 30000 });
        const controller = new AbortController();
        setTimeout(() => controller.abort(), 100);
        const answeredBefore = model.answered;
        await assert.rejects(ask({ signal: controller.signal }), err => err.kind === 'cancelled');
        assert.equal(model.answered, answeredBefore, 'cancelling must end the wait at once');
        // The server was not told: it is still waiting for the model.
        assert.equal(model.waiting.size, 1);
        model.answerNow();
        await settled();
        // Cancelled before it is sent: nothing is requested at all.
        const gone = new AbortController();
        gone.abort();
        await assert.rejects(ask({ signal: gone.signal }), err => err.kind === 'cancelled');
        assert.equal(model.waiting.size, 0);
    });

    Object.assign(TIMING, realTiming);
    Object.assign(model, { delayMs: 0, payload: completion(JSON.stringify(review)) });

    await check('a response that ends with nothing in it is not shown as a review', async () => {
        window.AI_REVIEW_API_ENDPOINT = endpoint('/api/cut-short');
        await assert.rejects(ask(), err => err.kind === 'server' && /ended its response after \d+ s without sending a review/.test(err.message));
    });

    await check('the platform\'s own timeout page is explained', async () => {
        window.AI_REVIEW_API_ENDPOINT = endpoint('/api/platform-timeout');
        await assert.rejects(ask(), err => err.kind === 'server' && /server's time limit for a review ran out/.test(err.message));
    });

    await check('any other error page keeps its status', async () => {
        window.AI_REVIEW_API_ENDPOINT = endpoint('/api/broken');
        await assert.rejects(ask(), err => err.kind === 'server' && err.message === 'AI review request failed (500)');
    });

    await check('a server that cannot be reached is reported as that', async () => {
        const { url, close } = await serveHandlers({});
        await close();
        window.AI_REVIEW_API_ENDPOINT = `${url}/api/ai-review`;
        await assert.rejects(ask(), err => err.kind === 'network' && /could not be reached \(.+\)\. Check the connection/.test(err.message));
    });
} finally {
    Object.assign(TIMING, realTiming);
    API_TIMEOUT_MS.aiReview = realDeadline;
    globalThis.fetch = realFetch;
    console.warn = realWarn;
    await server.close();
}

// ── What a run shows ────────────────────────────────────────────────────────
await check('durations read as a clock and as words', () => {
    assert.equal(aiReviewClock(0), '0:00');
    assert.equal(aiReviewClock(65400), '1:05');
    assert.equal(aiReviewClock(600000), '10:00');
    assert.equal(aiReviewDuration(42400), '42 s');
    assert.equal(aiReviewDuration(60000), '1 min');
    assert.equal(aiReviewDuration(83000), '1 min 23 s');
    assert.equal(aiReviewDuration(AI_REVIEW_SERVER_BUDGET_MS), '4 min 50 s');
});

await check('a finished run says how long it took and how much the model read', () => {
    const usage = { prompt_tokens: 212340, completion_tokens: 5120, completion_tokens_details: { reasoning_tokens: 3200 } };
    assert.equal(aiReviewRunSummary({ model: 'openai/gpt-5-nano', requestMs: 83000, usage }),
        'openai/gpt-5-nano answered in 1 min 23 s · 212,340 tokens read · 5,120 written (3,200 of them reasoning).');
    // No reasoning reported, or none done: nothing is said about it.
    assert.equal(aiReviewRunSummary({ model: 'm', requestMs: 9000, usage: { prompt_tokens: 1000, completion_tokens: 200, completion_tokens_details: { reasoning_tokens: 0 } } }),
        'm answered in 9 s · 1,000 tokens read · 200 written.');
    // The server passes on whatever usage OpenRouter gave, which can be nothing.
    assert.equal(aiReviewRunSummary({ model: 'm', requestMs: 9000, usage: null }), 'm answered in 9 s.');
    assert.equal(aiReviewRunSummary({ model: 'm', requestMs: 9000, usage: { prompt_tokens: 'many' } }), 'm answered in 9 s.');
});

await check('a running review shows what it waits for, a clock and a way to stop', async () => {
    const { document } = parseHTML('<!doctype html><html><body><div id="out">old result</div></body></html>');
    globalThis.document = document;
    const out = document.getElementById('out');
    const run = showAiReviewProgress(out, 'Gathering context…');
    try {
        const status = out.querySelector('[role="status"]');
        const note = out.querySelector('.ai-review-progress-note');
        const clock = out.querySelector('.ai-review-progress-clock');
        const cancel = out.querySelector('button.ai-review-cancel-btn');
        assert.ok(!out.textContent.includes('old result'));
        assert.equal(status.textContent, 'Gathering context…');
        assert.equal(clock.textContent, '0:00');
        // The clock is outside the announced region, or it would be read out every second.
        assert.ok(!status.contains(clock));
        assert.ok(note.hasAttribute('hidden'));
        assert.equal(run.requestMs(), 0);

        run.waitingFor('openai/gpt-5-nano');
        assert.equal(status.textContent, 'Waiting for openai/gpt-5-nano…');
        assert.ok(!note.hasAttribute('hidden'));
        assert.match(note.textContent, /up to 4 min 50 s/);

        assert.equal(run.signal.aborted, false);
        cancel.dispatchEvent(new document.defaultView.Event('click'));
        assert.equal(run.signal.aborted, true);
        assert.ok(cancel.hasAttribute('disabled'));
    } finally {
        run.stop();
    }

    // Another search has taken this one's place: nobody is waiting for the
    // answer, so the request is dropped at the next tick of the clock.
    let current = true;
    const stale = showAiReviewProgress(out, 'Gathering context…', () => current);
    try {
        current = false;
        await sleep(1100);
        assert.equal(stale.signal.aborted, true);
    } finally {
        stale.stop();
    }
});

console.log(`\nAI-review request tests: ${passed} passed, ${process.exitCode ? 'some' : 0} failed`);
