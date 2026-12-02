/*
 * Tests for the ClinGen/CGC/VICC oncogenicity evidence shown under the AI review:
 * the criteria table and scoring rules (api/_oncogenicity-criteria.js), what the
 * response normalizer makes of the codes a model returns, what both prompts tell
 * the model, and the table and point scale script.js draws from the result.
 *
 * The scoring is checked against the SOP paper's own worked examples (Horak et
 * al. 2022, PMID 35101336), so a change to a point value or a combining rule has
 * to disagree with the publication to get past this file.
 *
 * script.js cannot import the backend table (it is a classic script), so it
 * carries its own copy of each criterion's column and row. The parity section
 * below is what keeps the two from drifting.
 *
 * Run with: node tests/ai-review-oncogenicity.test.js
 */

import { parseHTML } from 'linkedom';
import handler from '../api/ai-review.js';
import JSON_PROMPT from '../api/_ai-review-prompt.js';
import HUMAN_PROMPT from '../api/_ai-review-prompt-human.js';
import { normalizeReview, REVIEW_SCHEMA } from '../api/_ai-review-result.js';
import {
    EVIDENCE_STRENGTHS, STRENGTH_POINTS, ONCOGENICITY_CRITERIA, ONCOGENICITY_CODES, ONCOGENICITY_POINT_RANGES,
    ONCOGENICITY_CRITERIA_GUIDANCE, pointsFor, classifyOncogenicityPoints, pointsAgreeWithClassification,
    scoreOncogenicityEvidence
} from '../api/_oncogenicity-criteria.js';

// Imported before a document exists, so the page's own start-up stays inert.
await import('../script.js');
const {
    ONCOGENICITY_STRENGTH_POINTS, ONCOGENICITY_TABLE_COLUMNS, ONCOGENICITY_TABLE_ROWS, ONCOGENICITY_TABLE_CRITERIA,
    ONCOGENICITY_SCALE_BANDS, oncogenicityPointsText, oncogenicityPointsLabel, oncogenicityScalePosition,
    oncogenicityBandFor, oncogenicityDisagreementText, buildOncogenicityEvidence, renderAiReview
} = globalThis.__variantSearchHelpers;

let passed = 0;
let failed = 0;
function check(name, cond, detail) {
    if (cond) { passed++; } else { failed++; console.error(`FAIL: ${name}${detail === undefined ? '' : ` — ${JSON.stringify(detail)}`}`); }
}
const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
const score = (...entries) => scoreOncogenicityEvidence(entries.map(entry => typeof entry === 'string' ? { code: entry } : entry));
const counted = scoring => scoring.criteria.map(item => item.code);
const dropped = scoring => scoring.not_counted.map(item => item.code);

// --- the criteria table ----------------------------------------------------

check('the SOP has seventeen criteria, each listed once', ONCOGENICITY_CODES.length === 17 && new Set(ONCOGENICITY_CODES).size === 17);
check('the strength points are the SOP\'s 8, 4, 2 and 1',
    same(EVIDENCE_STRENGTHS.map(strength => STRENGTH_POINTS[strength]), [8, 4, 2, 1]));

// A code spells out its own direction and strength (O/SB, then VS/S/M/P), so a
// criterion filed under the wrong strength shows up as a mismatch with its name.
const LETTERS = { VS: 'Very Strong', S: 'Strong', M: 'Moderate', P: 'Supporting' };
for (const criterion of ONCOGENICITY_CRITERIA) {
    const [, prefix, letters] = criterion.code.match(/^(O|SB)(VS|S|M|P)\d$/) || [];
    check(`${criterion.code} is filed under the direction and strength its code names`,
        (prefix === 'O' ? 'oncogenic' : 'benign') === criterion.direction && LETTERS[letters] === criterion.strength);
    check(`${criterion.code} has a definition and a category`, criterion.definition.length > 20 && criterion.category.length > 0);
    check(`${criterion.code} is ruled out only by criteria that exist`,
        (criterion.excludedBy || []).every(code => ONCOGENICITY_CODES.includes(code) && code !== criterion.code));
}
check('benign points are negative and oncogenic points positive',
    pointsFor('benign', 'Very Strong') === -8 && pointsFor('oncogenic', 'Very Strong') === 8 && pointsFor('benign', 'Supporting') === -1);
check('the six criteria the SOP lets a curator downgrade are the ones marked',
    same(ONCOGENICITY_CRITERIA.filter(c => c.downgradable).map(c => c.code), ['OVS1', 'OS2', 'OM1', 'OM2', 'OM4', 'SBS2']));

// No two criteria may rule each other out, directly or through a chain: the
// scoring would then drop both and count neither.
const excluders = new Map(ONCOGENICITY_CRITERIA.map(criterion => [criterion.code, criterion.excludedBy || []]));
const reaches = (from, target, seen = new Set()) => excluders.get(from).some(code => code === target
    || (!seen.has(code) && reaches(code, target, seen.add(code))));
check('no criterion is ruled out by one it rules out itself', ONCOGENICITY_CODES.every(code => !reaches(code, code)));

// The SOP's caveats, word for word from its Table 2.
for (const [code, expected] of [['OM1', ['OS1', 'OS3']], ['OM2', ['OVS1']], ['OM4', ['OS1', 'OS3', 'OM1']]]) {
    check(`${code} carries the SOP's own exclusions`, same(excluders.get(code), expected));
}
check('OM3 yields to OM1 and OM4 (the SOP) and to OS3 (the stronger hotspot tier)', same(excluders.get('OM3'), ['OM1', 'OM4', 'OS3']));

// --- point ranges ----------------------------------------------------------

for (const [total, expected] of [[-30, 'Benign'], [-7, 'Benign'], [-6, 'Likely benign'], [-1, 'Likely benign'],
    [0, 'Uncertain significance'], [5, 'Uncertain significance'], [6, 'Likely oncogenic'], [9, 'Likely oncogenic'],
    [10, 'Oncogenic'], [30, 'Oncogenic']]) {
    check(`${total} points is ${expected}`, classifyOncogenicityPoints(total) === expected);
}
let covered = true;
for (let total = -40; total <= 40; total++) {
    const matches = ONCOGENICITY_POINT_RANGES.filter(range => (range.min === null || total >= range.min) && (range.max === null || total <= range.max));
    if (matches.length !== 1) covered = false;
}
check('every whole total falls in exactly one range', covered);

// --- scoring: the paper's worked examples ----------------------------------

// "One strong criterion in support of oncogenicity (4 points) and three
// oncogenicity supporting criteria (3 points) were satisfied for BRAF
// p.Gly469Glu giving a total of 7 points which leads to likely oncogenic".
const g469e = score('OS2', 'OP1', 'OP3', 'OP4');
check('BRAF p.Gly469Glu: OS2, OP1, OP3 and OP4 make 7 points, Likely oncogenic',
    g469e.total_points === 7 && g469e.classification === 'Likely oncogenic' && same(counted(g469e), ['OS2', 'OP1', 'OP3', 'OP4']));

// "the SBS2 criterion was downgraded to supporting evidence level ... One
// supporting criterion in support of benign impact (−1 point) and one
// oncogenicity supporting criterion (1 point) were satisfied for KRAS
// p.Arg164Gln giving a total of 0 points which leads to a VUS".
const r164q = score({ code: 'SBS2', strength: 'Supporting' }, 'OP1');
const sbs2 = r164q.criteria.find(item => item.code === 'SBS2');
check('KRAS p.Arg164Gln: SBS2 at supporting strength and OP1 make 0 points, a VUS',
    r164q.total_points === 0 && r164q.classification === 'Uncertain significance');
check('a downgraded criterion reports the strength used and the one it came from',
    sbs2.points === -1 && sbs2.strength === 'Supporting' && sbs2.downgraded_from === 'Strong');

// The textbook oncogenic case: functional evidence, a strong hotspot, and the
// two supporting lines.
const v600e = score('OS2', 'OS3', 'OP1', 'OP4');
check('OS2, OS3, OP1 and OP4 reach the Oncogenic range at 10 points', v600e.total_points === 10 && v600e.classification === 'Oncogenic');
check('a common polymorphism is Benign on SBVS1 alone', score('SBVS1').total_points === -8 && score('SBVS1').classification === 'Benign');
check('no criterion met is 0 points, a VUS', same(score(), { criteria: [], not_counted: [], total_points: 0, classification: 'Uncertain significance' }));
check('an undowngraded criterion reports no earlier strength', v600e.criteria.every(item => item.downgraded_from === null));

// --- scoring: what the SOP does not allow ----------------------------------

// The double count a model is most prone to: a hotspot and the domain it lies
// in. Counted, it would lift OS3 + OP4 from a VUS (5) to Likely oncogenic (7).
const doubled = score('OS3', 'OM1', 'OP4');
check('OM1 beside OS3 is not counted', doubled.total_points === 5 && same(dropped(doubled), ['OM1']) && doubled.classification === 'Uncertain significance');
check('the reason names the criterion that rules it out', /OM1 cannot be applied together with OS3/.test(doubled.not_counted[0].reason));
check('OM2 beside OVS1 is not counted', score('OVS1', 'OM2').total_points === 8);
check('OM4 beside OS1 is not counted', score('OS1', 'OM4').total_points === 4);
check('OM4 beside OM1 is not counted', same(counted(score('OM1', 'OM4')), ['OM1']));
check('OM3 beside OM4 is not counted', same(counted(score('OM4', 'OM3')), ['OM4']));
// "OM3 cannot be used if OM1 is applicable": OM1 still applies to the variant
// even though OS1 keeps it from being used, so OM3 stays out as well.
const chain = score('OS1', 'OM1', 'OM3');
check('a criterion that is itself ruled out still rules out the ones that yield to it',
    same(counted(chain), ['OS1']) && same(dropped(chain).sort(), ['OM1', 'OM3']) && chain.total_points === 4);
check('several excluders are all named', /OM4 cannot be applied together with OS1, OS3 and OM1/.test(score('OS1', 'OS3', 'OM1', 'OM4').not_counted.find(n => n.code === 'OM4').reason));

// Tiers of one measurement: only the strongest stated tier counts.
check('only the strongest hotspot tier counts', same(counted(score('OP3', 'OM3', 'OS3')), ['OS3']));
check('SBVS1 already covers SBS1', score('SBS1', 'SBVS1').total_points === -8);
check('a variant above 1% in a population is not also absent from controls', same(counted(score('OP4', 'SBS1')), ['SBS1']));
// The SOP makes these two combinations conditional on what the evidence is
// about, which only the reviewer can judge - so they are left as stated.
check('OS1 with OS3 and with OS2 is left to the review', score('OS1', 'OS3', 'OS2').total_points === 12);

// Strength.
check('each downgradable criterion takes the points of the strength stated',
    ['OVS1', 'OS2', 'OM1', 'OM2', 'OM4'].every(code => score({ code, strength: 'Supporting' }).total_points === 1)
    && score({ code: 'OVS1', strength: 'Strong' }).total_points === 4 && score({ code: 'OVS1', strength: 'Moderate' }).total_points === 2
    && score({ code: 'SBS2', strength: 'Moderate' }).total_points === -2);
check('a strength above the criterion\'s own counts as the criterion\'s own', score({ code: 'OP4', strength: 'Strong' }).total_points === 1
    && score({ code: 'OM1', strength: 'Very Strong' }).criteria[0].downgraded_from === null);
const lowered = score({ code: 'OS3', strength: 'Supporting', evidence: 'weak hotspot' });
check('a fixed-strength criterion stated lower is not counted', lowered.total_points === 0 && same(dropped(lowered), ['OS3']));
check('and the reason says which criteria can be lowered', /OS3 is Strong or not met: only OVS1, OS2, OM1, OM2, OM4 and SBS2/.test(lowered.not_counted[0].reason));
check('a criterion that is not counted keeps the evidence stated for it', lowered.not_counted[0].evidence === 'weak hotspot');
check('a criterion dropped for its strength does not rule another one out', same(counted(score({ code: 'OS3', strength: 'Moderate' }, 'OM1')), ['OM1']));
check('the listed strength, restated, changes nothing', score({ code: 'OS2', strength: 'strong' }).total_points === 4);
check('an unreadable strength is taken as the listed one', score({ code: 'OS2', strength: 'medium' }).total_points === 4);

// Spellings a model may use.
check('ClinGen\'s suffix spelling of a modified strength is read', score('OS2_Supporting').total_points === 1 && score('ovs1_moderate').total_points === 2);
check('codes are read whatever their case or spacing', same(counted(score(' os2 ', 'Op4')), ['OS2', 'OP4']));
check('a bare list of codes is read', scoreOncogenicityEvidence(['OS3', 'OP4']).total_points === 5);
check('a criterion listed twice counts once, as first stated',
    score({ code: 'OS2', strength: 'Supporting' }, 'OS2').total_points === 1 && score('OP4', 'OP4', 'OP4').total_points === 1);
check('criteria come back in the SOP\'s order, not the model\'s', same(counted(score('OP4', 'SBP1', 'OS2')), ['OS2', 'OP4', 'SBP1']));
check('evidence is kept with its criterion', score({ code: 'OP4', evidence: '  absent from gnomAD ' }).criteria[0].evidence === 'absent from gnomAD');

// What is not a criterion.
const foreign = score({ code: 'PM2', evidence: 'rare' }, 'OP4');
check('a code from another framework is listed as not counted', foreign.total_points === 1 && same(dropped(foreign), ['PM2'])
    && /Not one of the ClinGen\/CGC\/VICC/.test(foreign.not_counted[0].reason));
check('an overlong code is cut short', score({ code: 'X'.repeat(200) }).not_counted[0].code.length === 24);
check('entries without a code are ignored', same(counted(scoreOncogenicityEvidence([null, 7, {}, { code: '' }, ['OS2'], { code: 'OP4' }])), ['OP4']));
check('a runaway list is cut off', scoreOncogenicityEvidence(Array.from({ length: 500 }, (_, i) => ({ code: `ZZ${i}` }))).not_counted.length === 40);
for (const absent of [undefined, null, 'OS2', {}, 5]) {
    check(`no list (${JSON.stringify(absent)}) is not the same as an empty one`, scoreOncogenicityEvidence(absent) === null);
}

// --- the normalized review -------------------------------------------------

const somaticOf = (somatic, context = {}) => normalizeReview({ somatic_oncogenicity: somatic }, context).somatic_oncogenicity;
const agreed = somaticOf({ classification: 'Oncogenic', rationale: 'r', evidence_codes: ['OS2', 'OS3', 'OP1', 'OP4'] });
check('the scoring travels with the somatic assessment', agreed.scoring.total_points === 10 && agreed.scoring.agrees_with_classification === true);
check('the model\'s raw list is replaced by the scored one', agreed.evidence_codes === undefined);

const overstated = somaticOf({ classification: 'Oncogenic', rationale: 'r', evidence_codes: ['OS3', 'OM1', 'OP4'] });
check('a classification the points do not reach is flagged', overstated.scoring.agrees_with_classification === false
    && overstated.scoring.classification === 'Uncertain significance');
check('and the model\'s own classification is left as written', overstated.classification === 'Oncogenic' && overstated.rationale === 'r');

check('a review with no list has nothing to draw', somaticOf({ classification: 'Oncogenic', rationale: 'r' }).scoring === null);
check('insufficient evidence with no criterion has nothing to draw', somaticOf({ classification: 'Insufficient evidence', evidence_codes: [] }).scoring === null);
check('a VUS with no criterion is still drawn, at 0 points', somaticOf({ classification: 'Uncertain significance', evidence_codes: [] }).scoring.total_points === 0);
check('an unsupported classification with no criteria is flagged',
    somaticOf({ classification: 'Likely oncogenic', evidence_codes: [] }).scoring.agrees_with_classification === false);
// The SOP has no "insufficient evidence" class; it calls few points a VUS.
check('insufficient evidence does not contradict a total in the VUS range',
    somaticOf({ classification: 'Insufficient evidence', evidence_codes: ['OP4'] }).scoring.agrees_with_classification === true
    && pointsAgreeWithClassification('Insufficient evidence', 'Likely oncogenic') === false);
check('a missing somatic assessment has nothing to draw', normalizeReview({}, {}).somatic_oncogenicity.scoring === null);
check('the germline assessment carries no scoring', !('scoring' in normalizeReview({ germline_pathogenicity: { classification: 'Benign' } }, {}).germline_pathogenicity));

// Through the endpoint, as the page receives it.
const realFetch = globalThis.fetch;
globalThis.fetch = async () => ({
    ok: true, status: 200,
    text: async () => JSON.stringify({ choices: [{ finish_reason: 'stop', message: { content: JSON.stringify({
        somatic_oncogenicity: { classification: 'Likely oncogenic', rationale: 'r', evidence_codes: [{ code: 'OS2', strength: null, evidence: 'assay' }, { code: 'OP1' }, { code: 'OP3' }, { code: 'OP4' }] }
    }) } }] })
});
const response = { code: 0, body: null, setHeader() {}, status(code) { this.code = code; return this; }, json(body) { this.body = body; return this; }, end() { return this; } };
try {
    await handler({ method: 'POST', headers: {}, body: { openrouter_api_key: 'sk-or-v1-0123456789abcdef0123', context: { gene: 'BRAF' } } }, response);
} finally {
    globalThis.fetch = realFetch;
}
check('the endpoint returns the scoring', response.code === 200 && response.body.review.somatic_oncogenicity.scoring.total_points === 7
    && response.body.review.somatic_oncogenicity.scoring.criteria[0].evidence === 'assay');

// --- what the prompts say --------------------------------------------------

for (const [label, prompt] of [['JSON', JSON_PROMPT], ['human', HUMAN_PROMPT]]) {
    check(`${label} prompt carries the criteria section`, prompt.includes(ONCOGENICITY_CRITERIA_GUIDANCE));
    check(`${label} prompt states every criterion with its strength and points`, ONCOGENICITY_CRITERIA.every(criterion => {
        const points = pointsFor(criterion.direction, criterion.strength);
        return prompt.includes(`- ${criterion.code} (${criterion.strength}, ${points} ${Math.abs(points) === 1 ? 'point' : 'points'}). ${criterion.definition}`);
    }));
}
check('the prompt gives the point range of every classification', [
    'Oncogenic at 10 or more', 'Likely oncogenic from 6 to 9', 'Uncertain significance from 0 to 5', 'Likely benign from -6 to -1', 'Benign at -7 or less'
].every(text => ONCOGENICITY_CRITERIA_GUIDANCE.includes(text)));
check('the prompt states the SOP\'s exclusions',
    ONCOGENICITY_CRITERIA_GUIDANCE.includes('Do not apply OM1 with OS1 or OS3; OM2 with OVS1; OM3 with OM1 or OM4; OM4 with OS1, OS3 or OM1.'));
check('the prompt names the criteria that may be lowered', ONCOGENICITY_CRITERIA_GUIDANCE.includes('OVS1, OS2, OM1, OM2, OM4 and SBS2 may be applied at a lower strength'));
// The section is shared by both prompts, so it must stay free of any output format.
check('the criteria section names no output format', !/JSON|schema|array/i.test(ONCOGENICITY_CRITERIA_GUIDANCE));
check('the criteria section has no stray backslashes', !ONCOGENICITY_CRITERIA_GUIDANCE.includes('\\'));
check('the schema asks for the evidence codes, naming all seventeen',
    same(REVIEW_SCHEMA.somatic_oncogenicity.evidence_codes[0].code.split(' | '), ONCOGENICITY_CODES));
check('the schema limits a stated strength to the downgradable criteria',
    REVIEW_SCHEMA.somatic_oncogenicity.evidence_codes[0].strength.includes('OVS1, OS2, OM1, OM2, OM4 or SBS2'));
check('the JSON prompt explains the evidence_codes field', JSON_PROMPT.includes('In somatic_oncogenicity.evidence_codes, give one entry for each'));
check('the human prompt asks for the criteria and the point total', HUMAN_PROMPT.includes('each evidence criterion applied with its code, strength, points'));

// --- parity: the table script.js draws is the table the backend scores -----

check('the page draws every criterion, once', same(ONCOGENICITY_TABLE_CRITERIA.map(c => c.code).sort(), [...ONCOGENICITY_CODES].sort()));
for (const drawn of ONCOGENICITY_TABLE_CRITERIA) {
    const scored = ONCOGENICITY_CRITERIA.find(criterion => criterion.code === drawn.code);
    check(`${drawn.code} is drawn in the column and row it is scored in`,
        scored && drawn.direction === scored.direction && drawn.strength === scored.strength && drawn.row === scored.category);
    check(`${drawn.code} has a column and a row on the page`,
        ONCOGENICITY_TABLE_COLUMNS.some(column => column.direction === drawn.direction && column.strength === drawn.strength)
        && ONCOGENICITY_TABLE_ROWS.includes(drawn.row) && drawn.text.length > 0);
}
check('the page uses the backend\'s points for each strength', same(ONCOGENICITY_STRENGTH_POINTS, STRENGTH_POINTS));
check('every row and column on the page holds a criterion',
    ONCOGENICITY_TABLE_ROWS.every(row => ONCOGENICITY_TABLE_CRITERIA.some(c => c.row === row))
    && ONCOGENICITY_TABLE_COLUMNS.every(column => ONCOGENICITY_TABLE_CRITERIA.some(c => c.direction === column.direction && c.strength === column.strength)));
// The scale's bands are the backend's ranges; only the two open ends are given a drawn limit.
check('the scale has the backend\'s classifications in order',
    same(ONCOGENICITY_SCALE_BANDS.map(band => band.classification), ONCOGENICITY_POINT_RANGES.map(range => range.classification)));
check('each band covers its range', ONCOGENICITY_SCALE_BANDS.every((band, index) => {
    const range = ONCOGENICITY_POINT_RANGES[index];
    return (range.min === null ? band.from < band.to : band.from === range.min) && (range.max === null ? band.to > band.from : band.to === range.max);
}));
check('the bands leave no gap between them', ONCOGENICITY_SCALE_BANDS.slice(1).every((band, index) => band.from === ONCOGENICITY_SCALE_BANDS[index].to + 1));
let bandsAgree = true;
for (let total = -40; total <= 40; total++) {
    if (oncogenicityBandFor(total).classification !== classifyOncogenicityPoints(total)) bandsAgree = false;
}
check('the band a total is drawn in is the classification the backend gives it', bandsAgree);

// --- the scale's geometry and wording --------------------------------------

const first = ONCOGENICITY_SCALE_BANDS[0].from;
const last = ONCOGENICITY_SCALE_BANDS.at(-1).to;
const slots = last - first + 1;
check('a total sits in the middle of its own slot', Math.abs(oncogenicityScalePosition(first).percent - 50 / slots) < 1e-9
    && Math.abs(oncogenicityScalePosition(last).percent - (100 - 50 / slots)) < 1e-9 && !oncogenicityScalePosition(0).offScale);
check('totals are drawn left to right', [-12, -7, -1, 0, 5, 9, 14].every((total, index, totals) => index === 0
    || oncogenicityScalePosition(total).percent > oncogenicityScalePosition(totals[index - 1]).percent));
check('a total beyond the drawing is pinned to the end and said to be off it',
    oncogenicityScalePosition(23).percent === oncogenicityScalePosition(last).percent && oncogenicityScalePosition(23).offScale
    && oncogenicityScalePosition(-14).percent === oncogenicityScalePosition(first).percent && oncogenicityScalePosition(-14).offScale);
check('a marker lies inside its own band', ONCOGENICITY_SCALE_BANDS.every(band => {
    const left = ((band.from - first) / slots) * 100;
    const right = ((band.to - first + 1) / slots) * 100;
    return [band.from, band.to].every(total => oncogenicityScalePosition(total).percent > left && oncogenicityScalePosition(total).percent < right);
}));
check('points are written with their sign', oncogenicityPointsText(4) === '+4' && oncogenicityPointsText(-8) === '−8' && oncogenicityPointsText(0) === '0');
check('and counted in the singular where there is one', oncogenicityPointsLabel(1) === '+1 point' && oncogenicityPointsLabel(-1) === '−1 point'
    && oncogenicityPointsLabel(7) === '+7 points' && oncogenicityPointsLabel(0) === '0 points');

check('agreement needs no note', oncogenicityDisagreementText('Oncogenic', agreed.scoring) === '');
check('a disagreement says both classifications and the total', oncogenicityDisagreementText('Oncogenic', overstated.scoring)
    === 'The review states Oncogenic, but the criteria that count add up to +5 points, which is Uncertain significance under the ClinGen/CGC/VICC point ranges.');
check('a classification backed by no criteria says so', /applied no ClinGen\/CGC\/VICC criteria/.test(
    oncogenicityDisagreementText('Likely oncogenic', somaticOf({ classification: 'Likely oncogenic', evidence_codes: [] }).scoring)));

// --- the drawn section -----------------------------------------------------

const { document } = parseHTML('<!doctype html><html><body><div id="out"></div></body></html>');
globalThis.document = document;

const drawn = buildOncogenicityEvidence(somaticOf({ classification: 'Likely oncogenic', rationale: 'r', evidence_codes: [
    { code: 'OS3', evidence: '61 samples at the residue' },
    { code: 'OM1', evidence: 'activation segment' },
    { code: 'OS2', strength: 'Moderate', evidence: '<img src=x onerror=alert(1)>' },
    { code: 'OP4', evidence: 'absent from gnomAD' },
    { code: 'PM2', evidence: 'rare' }
] }));
const boxes = selector => [...drawn.querySelectorAll(selector)];
const marked = Object.fromEntries(boxes('.onc-crit.is-met').map(box => [box.dataset.code, box.querySelector('.onc-crit-state').textContent]));
check('the applied criteria, and only those, are marked', same(Object.keys(marked).sort(), ['OP4', 'OS2', 'OS3']));
check('a marked cell shows its points', marked.OS3 === 'Applied: +4' && marked.OP4 === 'Applied: +1');
check('a downgraded cell shows the points and strength it counted at', marked.OS2 === 'Applied: +2 as Moderate');
check('a criterion the SOP rules out is shown as not counted', same(boxes('.onc-crit.is-not-counted').map(box => box.dataset.code), ['OM1']));
check('every criterion is in the table once', same(boxes('.onc-crit').map(box => box.dataset.code).sort(), [...ONCOGENICITY_CODES].sort()));
check('the table has the figure\'s columns', same(boxes('thead tr:nth-child(2) th').map(th => th.textContent),
    ['Evidence strength', 'Very Strong', 'Strong', 'Supporting', 'Supporting', 'Moderate', 'Strong', 'Very Strong'])
    && same(boxes('thead tr:nth-child(3) th').map(th => th.textContent), ['Points', '−8', '−4', '−1', '+1', '+2', '+4', '+8']));
check('the Benign and Oncogenic headings span their columns', same(boxes('th.onc-dir').map(th => [th.textContent, th.getAttribute('colspan')]), [['Benign', '3'], ['Oncogenic', '4']]));
check('the table has the rows in order', same(boxes('tbody th').map(th => th.textContent), ONCOGENICITY_TABLE_ROWS));
check('each row has a cell for every column', boxes('tbody tr').every(tr => tr.querySelectorAll('td').length === ONCOGENICITY_TABLE_COLUMNS.length));
// The stylesheet shows the first line only where the table scrolls sideways.
check('the table\'s own scrolling box follows the line that says it scrolls',
    same([...drawn.querySelector('.onc-table-block').children].map(child => child.className), ['onc-table-hint', 'onc-table-wrap'])
    && drawn.querySelector('.onc-table-wrap').getAttribute('tabindex') === '0' && drawn.querySelector('.onc-table-wrap table') !== null);
// Each criterion sits under the strength it is scored at: the n-th cell of a row is the n-th column.
check('a criterion is drawn under its own strength', ONCOGENICITY_TABLE_CRITERIA.every(criterion => {
    const cell = drawn.querySelector(`.onc-crit[data-code="${criterion.code}"]`).parentNode;
    const column = ONCOGENICITY_TABLE_COLUMNS[[...cell.parentNode.querySelectorAll('td')].indexOf(cell)];
    return column.direction === criterion.direction && column.strength === criterion.strength
        && cell.parentNode.querySelector('th').textContent === criterion.row;
}));

check('the total is written out', drawn.querySelector('.onc-total').textContent === '+7 points · Likely oncogenic · 3 criteria applied');
check('the marker is placed at the total', drawn.querySelector('.onc-scale-marker').getAttribute('style') === `left:${oncogenicityScalePosition(7).percent.toFixed(3)}%`
    && drawn.querySelector('.onc-scale-value').textContent === '+7 points');
check('the scale is described for a reader who cannot see it', drawn.querySelector('.onc-scale').getAttribute('aria-label') === 'ClinGen/CGC/VICC point scale. +7 points: Likely oncogenic.');
check('each band is named with its range', same(boxes('.onc-scale-label').map(label => label.textContent),
    ['BenignB≤ −7', 'Likely benignLB−6 to −1', 'Uncertain significanceVUS0 to 5', 'Likely oncogenicLO6 to 9', 'OncogenicO≥ 10']));
check('the band holding the total is the one emphasised', same(boxes('.onc-scale-label.is-active').map(label => label.querySelector('.onc-label-full').textContent), ['Likely oncogenic']));
check('agreement draws no warning', drawn.querySelector('.onc-disagreement') === null);

const applied = boxes('.onc-applied li').map(li => li.textContent);
check('the applied criteria are listed with strength, points and evidence', same(applied, [
    'OS2Moderate (lowered from Strong) · +2 points<img src=x onerror=alert(1)>',
    'OS3Strong · +4 points61 samples at the residue',
    'OP4Supporting · +1 pointabsent from gnomAD'
]));
check('what was not counted is listed with the reason', same(boxes('.onc-not-counted li').map(li => li.textContent), [
    'PM2Not one of the ClinGen/CGC/VICC oncogenicity criteria.rare',
    'OM1OM1 cannot be applied together with OS3.activation segment'
]));
// Model output is text: markup in it must arrive as characters, never as elements.
check('markup in the model\'s evidence stays text', drawn.querySelectorAll('img').length === 0);
check('the source is linked', drawn.querySelector('.onc-source a').getAttribute('href') === 'https://pubmed.ncbi.nlm.nih.gov/35101336/');
// Cut out of the card, the section still has to say who applied the criteria.
check('the section says the criteria were named by the AI review', drawn.querySelector('.onc-source').textContent
    === 'The AI review names the criteria; the points and their total are computed from the ClinGen/CGC/VICC oncogenicity SOP (Horak et al., 2022).');

// A criterion counts without a stated finding; the list says the finding is missing.
const unexplained = buildOncogenicityEvidence(somaticOf({ classification: 'Uncertain significance', evidence_codes: [
    { code: 'OS3' }, { code: 'OP4', evidence: 'absent from gnomAD' }, { code: 'OM1' }
] }));
check('an applied criterion with no finding says so', same([...unexplained.querySelectorAll('.onc-applied li')].map(li => li.textContent), [
    'OS3Strong · +4 pointsThe review gave no finding for this criterion.',
    'OP4Supporting · +1 pointabsent from gnomAD'
]) && unexplained.querySelectorAll('.onc-applied .onc-criteria-evidence.is-missing').length === 1);
check('a criterion that is not counted needs no such line', same([...unexplained.querySelectorAll('.onc-not-counted li')].map(li => li.textContent),
    ['OM1OM1 cannot be applied together with OS3.']));

const flagged = buildOncogenicityEvidence(overstated);
check('a disagreement is drawn above the scale', /The review states Oncogenic/.test(flagged.querySelector('.onc-disagreement').textContent)
    && flagged.querySelector('.onc-total').textContent.startsWith('+5 points · Uncertain significance'));
const empty = buildOncogenicityEvidence(somaticOf({ classification: 'Uncertain significance', evidence_codes: [] }));
check('no criteria: the table is drawn unmarked, with the total at 0', empty.querySelectorAll('.onc-crit.is-met').length === 0
    && empty.querySelectorAll('.onc-applied').length === 0 && empty.querySelector('.onc-total').textContent === '0 points · Uncertain significance · no criteria applied');
check('one criterion is counted in the singular', buildOncogenicityEvidence(somaticOf({ classification: 'Uncertain significance', evidence_codes: ['OP4'] }))
    .querySelector('.onc-total').textContent === '+1 point · Uncertain significance · 1 criterion applied');

for (const [label, somatic] of [['no scoring', { classification: 'Oncogenic' }], ['a null scoring', { scoring: null }],
    ['a missing assessment', undefined], ['a scoring without a total', { scoring: { criteria: [] } }]]) {
    check(`${label} draws nothing`, buildOncogenicityEvidence(somatic) === null);
}

// In the review as a whole: after the summary, before the therapy sections.
const out = document.getElementById('out');
renderAiReview(normalizeReview({ summary: 'S', somatic_oncogenicity: { classification: 'Oncogenic', rationale: 'r', evidence_codes: ['OS2', 'OS3', 'OP1', 'OP4'] } }, {}), out);
const order = [...out.children].map(child => child.className || child.textContent);
check('the section follows the summary', order.indexOf('onc-evidence') === order.indexOf('ai-review-summary') + 1
    && order.indexOf('onc-evidence') < order.indexOf('FDA-approved therapies'));
renderAiReview(normalizeReview({ summary: 'S', germline_pathogenicity: { classification: 'Benign' } }, {}), out);
check('a review without scoring renders as before', out.querySelector('.onc-evidence') === null && out.querySelector('.ai-review-summary') !== null);
// A reply from a backend that predates the scoring has no such field at all.
renderAiReview({ summary: 'S', pathogenicity: 'VUS', amp_tier: 'Tier III' }, out);
check('an older backend\'s reply still renders', out.querySelector('.onc-evidence') === null && out.querySelector('.ai-review-assessments') !== null);

console.log(`\nAI-review oncogenicity tests: ${passed} passed, ${failed} failed`);
if (failed > 0) process.exit(1);
