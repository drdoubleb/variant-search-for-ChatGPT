import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { runLookup, assertResolved } from './support/lookup-harness.js';
import '../script.js';

const {
    parseGenomicHgvs, geneMapTranscript, geneMapVariantLocus, geneMapProteinSpan,
    geneMapIntronJunction, geneMapDomains, geneMapGeometry
} = globalThis.__variantSearchHelpers;
const fixtures = JSON.parse(readFileSync(new URL('./fixtures/ensembl-gene-maps.json', import.meta.url), 'utf8'));

const tp53 = geneMapTranscript(fixtures.TP53.transcript, 'GRCh37');
assert.equal(tp53.exons.length, 11);
assert.equal(tp53.strand, -1);
assert.equal(tp53.exons[0].end, tp53.end);
assert.equal(geneMapTranscript(fixtures.TP53.transcript, 'GRCh38'), null);

for (const [hgvs, start, end] of [
    ['chr17:g.7577572T>A', 237, 237],    // M237L
    ['chr17:g.7577120C>T', 273, 273],    // R273H
    ['chr17:g.7577571_7577574del', 236, 237],
    ['chr17:g.7577572_7577573insA', 236, 237]
]) {
    assert.deepEqual(geneMapProteinSpan(tp53, parseGenomicHgvs(hgvs)), { start, end }, hgvs);
}
const intron = parseGenomicHgvs('chr17:g.7578000');
assert.deepEqual(geneMapVariantLocus(tp53, intron), { start: 7578000, end: 7578000 });
assert.equal(geneMapProteinSpan(tp53, intron), null);
assert.equal(geneMapProteinSpan(tp53, parseGenomicHgvs('chr17:g.7572927')), null, 'terminal stop codon');
assert.equal(geneMapVariantLocus(tp53, parseGenomicHgvs('chr7:g.7577572T>A')), null);
assert.equal(geneMapVariantLocus(tp53, parseGenomicHgvs('chr17:g.7571700T>A')), null, 'coordinate outside the transcript');
assert.equal(geneMapProteinSpan({ ...tp53, coding: tp53.coding.slice(1) }, parseGenomicHgvs('chr17:g.7577572T>A')), null,
    'incomplete CDS');

const egfr = geneMapTranscript(fixtures.EGFR.transcript, 'GRCh37');
assert.equal(egfr.strand, 1);
assert.deepEqual(geneMapProteinSpan(egfr, parseGenomicHgvs('chr7:g.55259515T>G')), { start: 858, end: 858 });
const malat1 = geneMapTranscript(fixtures.MALAT1.transcript, 'GRCh38');
const noncoding = parseGenomicHgvs('chr11:g.65500000');
assert.deepEqual(geneMapVariantLocus(malat1, noncoding), { start: 65500000, end: 65500000 });
assert.equal(malat1.protein, null);
assert.equal(geneMapProteinSpan(malat1, noncoding), null);

// Exon numbering includes the 5′ UTR exon. Count only coding bases, in transcript order.
const join = (transcript, hgvs) => geneMapIntronJunction(transcript, parseGenomicHgvs(hgvs));
const tp53Junction = { fraction: 224 / 393, label: 'Exons 6 and 7 join between amino acids 224 and 225' };
assert.deepEqual(geneMapIntronJunction(tp53, intron), tp53Junction);
assert.deepEqual(join(tp53, 'chr17:g.7577609_7578176del'), tp53Junction, 'whole intron');
assert.deepEqual(join(egfr, 'chr7:g.55210997'), {
    fraction: 80 / 1210, label: 'Exons 2 and 3 join between amino acids 80 and 81'
});
assert.deepEqual(join(egfr, 'chr7:g.55087059_55087060insA'), {
    fraction: 88 / (3 * 1210), label: 'Exons 1 and 2 join within the codon for amino acid 30'
});
assert.deepEqual(join(tp53, 'chr17:g.7577498'), {
    fraction: 782 / (3 * 393), label: 'Exons 7 and 8 join within the codon for amino acid 261'
});
for (const hgvs of [
    'chr17:g.7578177', 'chr17:g.7577608_7577610del', 'chr17:g.7578176_7578177insA',
    'chr17:g.7580000', 'chr17:g.7579920', 'chr17:g.7572927', 'chr7:g.7578000'
]) assert.equal(join(tp53, hgvs), null, hgvs);
assert.equal(geneMapIntronJunction({ ...tp53, coding: tp53.coding.slice(1) }, intron), null, 'incomplete CDS');
assert.equal(geneMapIntronJunction(malat1, noncoding), null);
const splitStop = geneMapTranscript({
    ...fixtures.EGFR.transcript, start: 100, end: 121,
    Exon: [{ start: 100, end: 106 }, { start: 120, end: 121 }],
    Translation: { id: egfr.protein.id, length: 2, start: 100, end: 121 }
}, 'GRCh37');
assert.equal(join(splitStop, 'chr7:g.110'), null, 'a junction within the terminal stop has no amino acid');

// The junction is inside the DNA-binding domain, but the variant has no residue span.
const page = await runLookup({ input: '17 7578176 TP53 C T' }, {
    route(url, key, respond) {
        if (key === 'myvariant.info/v1/variant/chr17:g.7578176C>T') {
            return respond({ _id: 'chr17:g.7578176C>T', snpeff: { ann: { genename: 'TP53' } } });
        }
        if (url.hostname !== 'grch37.rest.ensembl.org') return;
        if (url.pathname === '/lookup/symbol/homo_sapiens/TP53') return respond(fixtures.TP53.gene);
        if (url.pathname === `/lookup/id/${tp53.id}`) return respond(fixtures.TP53.transcript);
        if (url.pathname === `/overlap/translation/${tp53.protein.id}`) return respond(fixtures.TP53.domains);
    }
});
assertResolved(assert, page);
const [exonTrack, proteinTrack] = page.document.querySelectorAll('#geneMap .gene-map-track');
assert.ok(exonTrack.querySelector('.gene-map-pointer:not(.gene-map-junction)'));
assert.equal(proteinTrack.querySelector('.gene-map-junction').style.left, `${100 * tp53Junction.fraction}%`);
assert.equal(proteinTrack.querySelector('.gene-map-position').textContent, `Intronic variant · ${tp53Junction.label}`);
assert.ok(proteinTrack.querySelector('[role="img"]').getAttribute('aria-label').includes(tp53Junction.label));
assert.ok(proteinTrack.querySelector('.gene-map-domains'));
assert.equal(proteinTrack.querySelector('.gene-map-domain-hit, .gene-map-label-at-query, .gene-map-affected-span'), null);
assert.doesNotMatch(proteinTrack.textContent, /overlaps query|location unavailable/);

const domains = geneMapDomains(fixtures.TP53.domains, tp53.protein.length);
assert.deepEqual(domains.map(({ id, start, end }) => [id, start, end]), [
    ['PF08563', 6, 29], ['PF00870', 95, 288], ['PF07710', 318, 358]
]);
assert.equal(geneMapDomains([...fixtures.TP53.domains, { type: 'Pfam', id: 'PF00000', start: 1, end: 394 }], 393).length, 3);
assert.deepEqual(geneMapGeometry({ start: 100, end: 199 }, { start: 189, end: 198 }, true), { left: 1, width: 10 });
console.log('Gene map assembly, strand, coding span and domain tests passed');
