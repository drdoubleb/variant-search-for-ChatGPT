// ClinGen/CGC/VICC somatic oncogenicity criteria: the evidence codes, the
// points each one carries, the rules for combining them, and the point range
// of each classification.
//
// Source: Horak P, et al. Standards for the classification of pathogenicity of
// somatic variants in cancer (oncogenicity): joint recommendations of ClinGen,
// CGC, and VICC. Genet Med 2022;24:986-998 (PMID 35101336). The criteria and
// their caveats are its Tables 2 and 3; the point ranges are its Figure 1. That
// figure is captioned "not all criteria are listed" - it leaves out OM1, OM2
// and OP2 - so this file follows the tables, which hold all seventeen.
//
// One definition serves three readers, so they cannot drift apart:
//   - the prompt (./_ai-review-prompt-core.js) lists the criteria for the model;
//   - the response normalizer (./_ai-review-result.js) scores the codes the
//     model returns, so the points on screen never depend on the model's own
//     arithmetic;
//   - script.js draws the evidence table. A classic script cannot import this
//     module, so it carries its own copy of each code's column and row, and
//     tests/ai-review-oncogenicity.test.js fails when the two disagree.
//
// The leading underscore keeps Vercel from deploying this file as a Serverless
// Function (see tests/vercel-function-count.test.js).

// Strongest first. A criterion applied at a lower strength takes that strength's
// points; benign criteria take the same points with a minus sign.
export const EVIDENCE_STRENGTHS = ['Very Strong', 'Strong', 'Moderate', 'Supporting'];
export const STRENGTH_POINTS = { 'Very Strong': 8, 'Strong': 4, 'Moderate': 2, 'Supporting': 1 };

// `category` is the row of the SOP's overview figure the criterion belongs to.
// The figure has no row for OP2, so it gets one of its own; OM1 and OM2 sit
// where the ACMG/AMP table puts their germline counterparts (PM1 with the
// functional data, PM4 with the predictive data).
//
// `downgradable` marks the six criteria the SOP lets a curator apply at a lower
// strength when the evidence only partly meets them.
//
// `excludedBy` lists criteria that rule this one out. Most are the SOP's own
// caveats ("This rule cannot be used if OS1 or OS3 is applicable"). The rest
// follow from thresholds that cannot both hold: the three hotspot criteria and
// the two frequency criteria are tiers of one measurement, and a variant above
// 1% in a population is not absent from controls. Two caveats are conditional
// and stay with the model: OS3 beside OS1, and OS2 beside OS1, are allowed only
// for evidence about the particular nucleotide change.
export const ONCOGENICITY_CRITERIA = [
    {
        code: 'OVS1', direction: 'oncogenic', strength: 'Very Strong', category: 'Predictive Data', downgradable: true,
        definition: 'Null variant (nonsense, frameshift, canonical ±1 or 2 splice sites, initiation codon, single or multi-exon deletion) in a bona fide tumor suppressor gene.'
    },
    {
        code: 'OS1', direction: 'oncogenic', strength: 'Strong', category: 'Predictive Data',
        definition: 'Same amino acid change as a previously established oncogenic variant (using this standard), regardless of nucleotide change.'
    },
    {
        code: 'OS2', direction: 'oncogenic', strength: 'Strong', category: 'Functional Data', downgradable: true,
        definition: 'Well-established in vitro or in vivo functional studies supportive of an oncogenic effect of the variant.'
    },
    {
        code: 'OS3', direction: 'oncogenic', strength: 'Strong', category: 'Cancer Hotspots',
        definition: 'Located in one of the hotspots in cancerhotspots.org with at least 50 samples with a somatic variant at the same amino acid position, and the same amino acid change count in cancerhotspots.org in at least 10 samples.'
    },
    {
        code: 'OM1', direction: 'oncogenic', strength: 'Moderate', category: 'Functional Data', downgradable: true,
        excludedBy: ['OS1', 'OS3'],
        definition: 'Located in a critical and well-established part of a functional domain (for example, the active site of an enzyme).'
    },
    {
        code: 'OM2', direction: 'oncogenic', strength: 'Moderate', category: 'Predictive Data', downgradable: true,
        excludedBy: ['OVS1'],
        definition: 'Protein length changes as a result of in-frame deletions or insertions in a known oncogene or tumor suppressor gene, or stop-loss variants in a known tumor suppressor gene.'
    },
    {
        code: 'OM3', direction: 'oncogenic', strength: 'Moderate', category: 'Cancer Hotspots',
        excludedBy: ['OM1', 'OM4', 'OS3'],
        definition: 'Located in one of the hotspots in cancerhotspots.org with fewer than 50 samples with a somatic variant at the same amino acid position, and the same amino acid change count in cancerhotspots.org is at least 10.'
    },
    {
        code: 'OM4', direction: 'oncogenic', strength: 'Moderate', category: 'Predictive Data', downgradable: true,
        excludedBy: ['OS1', 'OS3', 'OM1'],
        definition: 'Missense variant at an amino acid residue where a different missense variant determined to be oncogenic (using this standard) has been documented. The amino acid difference from the reference should be greater than or about the same as for the missense change determined to be oncogenic.'
    },
    {
        code: 'OP1', direction: 'oncogenic', strength: 'Supporting', category: 'Computational Evidence',
        definition: 'All utilized lines of computational evidence support an oncogenic effect of the variant (conservation, evolutionary, splicing impact).'
    },
    {
        code: 'OP2', direction: 'oncogenic', strength: 'Supporting', category: 'Tumor Type',
        definition: 'Somatic variant in a gene in a malignancy with a single genetic etiology (for example, retinoblastoma is caused by bi-allelic RB1 inactivation).'
    },
    {
        code: 'OP3', direction: 'oncogenic', strength: 'Supporting', category: 'Cancer Hotspots',
        excludedBy: ['OS3', 'OM3'],
        definition: 'Located in one of the hotspots in cancerhotspots.org, and the count for the particular amino acid change in cancerhotspots.org is below 10.'
    },
    {
        code: 'OP4', direction: 'oncogenic', strength: 'Supporting', category: 'Population Data',
        excludedBy: ['SBVS1', 'SBS1'],
        definition: 'Absent from controls, or at an extremely low frequency, in gnomAD.'
    },
    {
        code: 'SBVS1', direction: 'benign', strength: 'Very Strong', category: 'Population Data',
        definition: 'Minor allele frequency above 5% in gnomAD in any of five general continental populations: African, East Asian, European (Non-Finnish), Latino, and South Asian.'
    },
    {
        code: 'SBS1', direction: 'benign', strength: 'Strong', category: 'Population Data',
        excludedBy: ['SBVS1'],
        definition: 'Minor allele frequency above 1% in gnomAD in any of five general continental populations: African, East Asian, European (Non-Finnish), Latino, and South Asian.'
    },
    {
        code: 'SBS2', direction: 'benign', strength: 'Strong', category: 'Functional Data', downgradable: true,
        definition: 'Well-established in vitro or in vivo functional studies show no oncogenic effects.'
    },
    {
        code: 'SBP1', direction: 'benign', strength: 'Supporting', category: 'Computational Evidence',
        definition: 'All utilized lines of computational evidence suggest no impact of the variant (conservation, evolutionary, splicing impact).'
    },
    {
        code: 'SBP2', direction: 'benign', strength: 'Supporting', category: 'Predictive Data',
        definition: 'A synonymous (silent) variant for which splicing prediction algorithms predict no impact on the splice consensus sequence and no new splice site, and the nucleotide is not highly conserved.'
    }
];

// Point totals are whole numbers, so the ranges meet without overlapping.
// null marks the open end of a range.
export const ONCOGENICITY_POINT_RANGES = [
    { classification: 'Benign', min: null, max: -7 },
    { classification: 'Likely benign', min: -6, max: -1 },
    { classification: 'Uncertain significance', min: 0, max: 5 },
    { classification: 'Likely oncogenic', min: 6, max: 9 },
    { classification: 'Oncogenic', min: 10, max: null }
];

export const ONCOGENICITY_CODES = ONCOGENICITY_CRITERIA.map(criterion => criterion.code);
const DOWNGRADABLE_CODES = ONCOGENICITY_CRITERIA.filter(criterion => criterion.downgradable).map(criterion => criterion.code);
const CRITERION_BY_CODE = new Map(ONCOGENICITY_CRITERIA.map((criterion, order) => [criterion.code, { ...criterion, order }]));

// A reply holds seventeen codes at most. The cap keeps a garbled list from
// turning into a long run of "not counted" rows.
const MAX_ENTRIES = 40;
const MAX_CODE_LENGTH = 24;

const cleanText = value => typeof value === 'string' ? value.trim() : '';
const listWords = words => words.length > 1 ? `${words.slice(0, -1).join(', ')} and ${words.at(-1)}` : words.join('');

export function pointsFor(direction, strength) {
    return (direction === 'benign' ? -1 : 1) * STRENGTH_POINTS[strength];
}

export function classifyOncogenicityPoints(total) {
    return ONCOGENICITY_POINT_RANGES.find(range => (range.min === null || total >= range.min)
        && (range.max === null || total <= range.max)).classification;
}

// "Insufficient evidence" is this site's label, and the SOP has no such class:
// it calls a variant with few points one of uncertain significance. The two
// do not contradict each other.
export function pointsAgreeWithClassification(stated, pointsClassification) {
    return stated === pointsClassification
        || (stated === 'Insufficient evidence' && pointsClassification === 'Uncertain significance');
}

function parseStrength(value) {
    const key = cleanText(value).toLowerCase().replace(/[^a-z]/g, '');
    return EVIDENCE_STRENGTHS.find(strength => strength.toLowerCase().replace(' ', '') === key) || null;
}

// One entry of the model's list: { code, strength, evidence }, or a bare code.
// ClinGen writes a modified strength as a suffix (OS2_Moderate), so that
// spelling is read too.
function parseEntry(raw) {
    const entry = typeof raw === 'string' ? { code: raw } : raw;
    if (!entry || typeof entry !== 'object' || Array.isArray(entry)) return null;
    const [code, ...suffix] = cleanText(entry.code).toUpperCase().replace(/\s+/g, '').split('_');
    if (!code) return null;
    return {
        code,
        strength: parseStrength(entry.strength) || parseStrength(suffix.join('')),
        evidence: cleanText(entry.evidence) || cleanText(entry.rationale)
    };
}

// Score the evidence codes a review returned. Returns null when the review
// holds no list at all, so the caller can tell "nothing scored" from "scored,
// and no criterion met".
//
// The model says which criteria the variant meets; everything after that is
// decided here from the table above:
//   - a code outside the SOP is not counted;
//   - a criterion counts once, however often it is listed;
//   - a criterion counts at its own strength, or at a lower one where the SOP
//     allows that. A stated strength above the criterion's own is read as the
//     criterion being met, at the strength the SOP gives it. A lower strength
//     on a criterion the SOP does not let a curator downgrade means the
//     criterion is not fully met, so it is not counted;
//   - a criterion ruled out by another one the review also lists is not
//     counted. This is judged against everything the review lists as met, not
//     only against what survives, because the SOP's wording is "cannot be used
//     if OM1 is applicable" - and OM1 is applicable even where OS1 keeps it
//     from being used.
// Whatever is not counted is returned with the reason, so the page can show it.
export function scoreOncogenicityEvidence(rawEntries) {
    if (!Array.isArray(rawEntries)) return null;
    const met = new Map();
    const notCounted = [];
    const seen = new Set();
    for (const raw of rawEntries.slice(0, MAX_ENTRIES)) {
        const entry = parseEntry(raw);
        if (!entry || seen.has(entry.code)) continue;
        seen.add(entry.code);
        const criterion = CRITERION_BY_CODE.get(entry.code);
        if (!criterion) {
            notCounted.push({
                code: entry.code.slice(0, MAX_CODE_LENGTH),
                reason: 'Not one of the ClinGen/CGC/VICC oncogenicity criteria.',
                evidence: entry.evidence
            });
            continue;
        }
        const weaker = entry.strength
            && EVIDENCE_STRENGTHS.indexOf(entry.strength) > EVIDENCE_STRENGTHS.indexOf(criterion.strength);
        if (weaker && !criterion.downgradable) {
            notCounted.push({
                code: criterion.code,
                reason: `Stated at ${entry.strength} strength, but ${criterion.code} is ${criterion.strength} or not met: `
                    + `only ${listWords(DOWNGRADABLE_CODES)} can be applied at a lower strength.`,
                evidence: entry.evidence
            });
            continue;
        }
        met.set(criterion.code, { criterion, strength: weaker ? entry.strength : criterion.strength, evidence: entry.evidence });
    }

    const criteria = [];
    for (const { criterion, strength, evidence } of [...met.values()].sort((a, b) => a.criterion.order - b.criterion.order)) {
        const excluders = (criterion.excludedBy || []).filter(code => met.has(code));
        if (excluders.length) {
            notCounted.push({
                code: criterion.code,
                reason: `${criterion.code} cannot be applied together with ${listWords(excluders)}.`,
                evidence
            });
            continue;
        }
        criteria.push({
            code: criterion.code,
            strength,
            points: pointsFor(criterion.direction, strength),
            downgraded_from: strength === criterion.strength ? null : criterion.strength,
            evidence
        });
    }
    const totalPoints = criteria.reduce((sum, item) => sum + item.points, 0);
    return {
        criteria,
        not_counted: notCounted,
        total_points: totalPoints,
        classification: classifyOncogenicityPoints(totalPoints)
    };
}

// The criteria as the prompt states them. Plain text: nothing here names an
// output format, because both prompts share it (see ./_ai-review-prompt-core.js).
const signedPoints = points => `${points} ${Math.abs(points) === 1 ? 'point' : 'points'}`;
const criterionLine = criterion => `- ${criterion.code} (${criterion.strength}, ${signedPoints(pointsFor(criterion.direction, criterion.strength))}). ${criterion.definition}`;
const criteriaLines = direction => ONCOGENICITY_CRITERIA.filter(criterion => criterion.direction === direction).map(criterionLine).join('\n');
const rangeText = ({ classification, min, max }) => min === null ? `${classification} at ${max} or less`
    : max === null ? `${classification} at ${min} or more` : `${classification} from ${min} to ${max}`;
// "Do not apply OM1 with OS1 or OS3", built from the SOP's own caveats only -
// the tiered criteria are covered by the sentence that follows it.
const TIERED = new Set(['OS3', 'OM3', 'OP3', 'SBVS1', 'SBS1', 'OP4']);
const exclusionText = ONCOGENICITY_CRITERIA
    .map(criterion => [criterion.code, (criterion.excludedBy || []).filter(code => !(TIERED.has(criterion.code) && TIERED.has(code)))])
    .filter(([, excluders]) => excluders.length)
    .map(([code, excluders]) => `${code} with ${excluders.length > 1 ? `${excluders.slice(0, -1).join(', ')} or ${excluders.at(-1)}` : excluders[0]}`)
    .join('; ');

export const ONCOGENICITY_CRITERIA_GUIDANCE = `Somatic oncogenicity evidence criteria

Base the somatic oncogenicity classification on the ClinGen/CGC/VICC criteria below. Apply a criterion only when the supplied context or well-established knowledge shows that the queried variant meets it, and name the finding and its source. Add up the points of the criteria applied. The total gives the classification: ${[...ONCOGENICITY_POINT_RANGES].reverse().map(rangeText).join(', ')}. Use Insufficient evidence when the criteria cannot be evaluated, for example when no specific variant was submitted.

Criteria supporting oncogenicity
${criteriaLines('oncogenic')}

Criteria supporting a benign effect
${criteriaLines('benign')}

Rules for combining criteria
- ${listWords(DOWNGRADABLE_CODES)} may be applied at a lower strength when the evidence only partly meets the criterion. State the strength used. A criterion then carries that strength's points: ${EVIDENCE_STRENGTHS.map(strength => `${strength} ${STRENGTH_POINTS[strength]}`).join(', ')}, negative for a benign criterion. Every other criterion keeps its listed strength.
- Do not apply ${exclusionText}.
- Apply at most one of the hotspot criteria OS3, OM3, and OP3, and at most one of the population criteria SBVS1, SBS1, and OP4. COSMIC or a tumor-type-specific study may stand in for cancerhotspots.org when it covers the tumor type better.
- Apply OS3 or OS2 together with OS1 only when the hotspot counts or the functional studies are for the particular nucleotide change.
- Count OP1 or SBP1 once, however many predictors agree.`;
