// Prüft den Rechenkern gegen Handrechnungen. Ausführen: node test/statik.test.js
const assert = require('assert');
const { solveSystem } = require('../solver.js');

function modell() {
  let id = 1;
  const M = { EI: 1e4, dehnstarr: true, nodes: [], members: [], loads: [] };
  return {
    M,
    knoten: (x, y, lager, gelenk) => { const n = { id: id++, x, y, sup: lager ? { type: lager[0], angle: lager[1] || 0 } : null, hinge: !!gelenk }; M.nodes.push(n); return n.id; },
    stab: (a, b, type = 'beam') => { const m = { id: id++, a, b, type, EI: 1e4 }; M.members.push(m); return m.id; },
    q: (member, qa, qb, ta = 0, tb = 1, dir = 'vert') => M.loads.push({ id: id++, kind: 'q', member, qa, qb, ta, tb, dir }),
    F: (node, F, ang = 270) => M.loads.push({ id: id++, kind: 'F', node, F, ang }),
    Mo: (node, M_) => M.loads.push({ id: id++, kind: 'M', node, M: M_ })
  };
}
const nah = (ist, soll, text) => assert.ok(Math.abs(ist - soll) < 1e-6, `${text}: ${ist} statt ${soll}`);
let ok = 0;
function fall(name, f) { f(); ok++; console.log('ok  ' + name); }

fall('Einfeldträger mit Streckenlast und Einzellast', () => {
  const t = modell(), a = t.knoten(0, 0, ['fest']), c = t.knoten(2, 0), b = t.knoten(6, 0, ['los']);
  const m1 = t.stab(a, c), m2 = t.stab(c, b); t.q(m1, 10, 10); t.q(m2, 10, 10); t.F(c, 20);
  const r = solveSystem(t.M);
  assert.strictEqual(r.info.n, 0);
  nah(r.react.get(a).y, 130 / 3, 'A_V'); nah(r.react.get(b).y, 110 / 3, 'B_V');
  nah(r.mem.get(m1).at(2).M, 200 / 3, 'M an der Einzellast');
});
fall('Zweifeld-Durchlaufträger (1-fach unbestimmt)', () => {
  const t = modell(), a = t.knoten(0, 0, ['fest']), b = t.knoten(5, 0, ['los']), c = t.knoten(10, 0, ['los']);
  const m1 = t.stab(a, b), m2 = t.stab(b, c); t.q(m1, 10, 10); t.q(m2, 10, 10);
  const r = solveSystem(t.M);
  assert.strictEqual(r.info.n, 1);
  nah(r.react.get(a).y, 18.75, 'A'); nah(r.react.get(b).y, 62.5, 'B'); nah(r.mem.get(m1).at(5).M, -31.25, 'M_B');
});
fall('Gerberträger', () => {
  const t = modell(), a = t.knoten(0, 0, ['einsp', 270]), g = t.knoten(2, 0, null, true), b = t.knoten(6, 0, ['los']), e = t.knoten(8, 0);
  const m1 = t.stab(a, g), m2 = t.stab(g, b); t.stab(b, e); t.q(m1, 10, 10); t.q(m2, 10, 10); t.F(e, 10);
  const r = solveSystem(t.M);
  assert.strictEqual(r.info.n, 0);
  nah(r.react.get(a).y, 35, 'A_V'); nah(r.react.get(a).m, 50, 'M_A'); nah(r.react.get(b).y, 35, 'B_V');
  nah(r.mem.get(m2).ext[0].M, 11.25, 'Feldmoment'); nah(r.mem.get(m2).at(4).M, -20, 'M_B');
});
fall('Fachwerk', () => {
  const t = modell(), n0 = t.knoten(0, 0, ['fest']), n3 = t.knoten(3, 0), n6 = t.knoten(6, 0), n9 = t.knoten(9, 0, ['los']), o3 = t.knoten(3, 3), o6 = t.knoten(6, 3);
  const ids = [[n0, n3], [n3, n6], [n6, n9], [o3, o6], [n0, o3], [o6, n9], [n3, o3], [n6, o6], [o3, n6]].map(([a, b]) => t.stab(a, b, 'pendel'));
  t.F(n3, 20); t.F(n6, 20);
  const r = solveSystem(t.M);
  assert.strictEqual(r.info.n, 0);
  nah(r.react.get(n0).y, 20, 'A'); nah(r.mem.get(ids[0]).at(0).N, 20, 'Untergurt'); nah(r.mem.get(ids[3]).at(0).N, -20, 'Obergurt');
  nah(r.mem.get(ids[4]).at(0).N, -20 * Math.SQRT2, 'Diagonale'); nah(r.mem.get(ids[8]).at(0).N, 0, 'Nullstab');
});
fall('Loslager um 45° gedreht', () => {
  const t = modell(), a = t.knoten(0, 0, ['fest']), c = t.knoten(2, 0), b = t.knoten(4, 0, ['los', 45]);
  t.stab(a, c); t.stab(c, b); t.F(c, 10);
  const r = solveSystem(t.M);
  nah(r.react.get(a).x, 5, 'A_H'); nah(r.react.get(a).y, 5, 'A_V'); nah(r.react.get(b).x, -5, 'B_H'); nah(r.react.get(b).y, 5, 'B_V');
});
fall('Kragarm mit Dreieckslast und Moment', () => {
  const t = modell(), a = t.knoten(0, 0, ['einsp', 270]), b = t.knoten(4, 0);
  const m = t.stab(a, b); t.q(m, 12, 0); t.Mo(b, 10);
  const r = solveSystem(t.M);
  nah(r.react.get(a).y, 24, 'A_V'); nah(r.react.get(a).m, 22, 'M_A'); nah(r.mem.get(m).at(4).M, 10, 'M am Ende');
});
fall('Dreigelenkrahmen', () => {
  const t = modell(), a = t.knoten(0, 0, ['fest']), b = t.knoten(0, 4), c = t.knoten(4, 4, null, true), d = t.knoten(8, 4), e = t.knoten(8, 0, ['fest']);
  t.stab(a, b); const m2 = t.stab(b, c), m3 = t.stab(c, d); t.stab(e, d); t.q(m2, 10, 10); t.q(m3, 10, 10); t.F(b, 15, 0);
  const r = solveSystem(t.M);
  assert.strictEqual(r.info.n, 0);
  nah(r.react.get(a).x, 12.5, 'A_H'); nah(r.react.get(a).y, 32.5, 'A_V'); nah(r.react.get(e).x, -27.5, 'B_H'); nah(r.react.get(e).y, 47.5, 'B_V');
});
fall('Teil-Streckenlast', () => {
  const t = modell(), a = t.knoten(0, 0, ['fest']), b = t.knoten(6, 0, ['los']);
  t.q(t.stab(a, b), 10, 10, 0.5, 1);
  const r = solveSystem(t.M);
  nah(r.react.get(a).y, 7.5, 'A'); nah(r.react.get(b).y, 22.5, 'B');
});
fall('Geneigter Stab mit senkrechter Last', () => {
  const t = modell(), a = t.knoten(0, 0, ['fest']), b = t.knoten(4, 3, ['los']);
  const m = t.stab(a, b); t.q(m, 10, 10);
  const r = solveSystem(t.M);
  nah(r.react.get(a).y, 25, 'A'); nah(r.mem.get(m).ext[0].M, 25, 'max M');
});
fall('Verschiebliches System wird erkannt', () => {
  const t = modell(), a = t.knoten(0, 0, ['los']), b = t.knoten(4, 0, ['los']);
  t.stab(a, b); t.F(b, 10, 0);
  const r = solveSystem(t.M);
  assert.strictEqual(r.ok, false); assert.strictEqual(r.mech, true);
});
fall('Gleichgewicht ist in allen Fällen erfüllt', () => {
  const t = modell(), a = t.knoten(0, 0, ['einsp']), b = t.knoten(0, 4), c = t.knoten(6, 4), d = t.knoten(6, 0, ['einsp']);
  t.stab(a, b); const m = t.stab(b, c); t.stab(d, c); t.q(m, 10, 6); t.F(b, 10, 0);
  const r = solveSystem(t.M);
  assert.strictEqual(r.info.n, 3);
  nah(r.eq.x, 0, 'ΣH'); nah(r.eq.y, 0, 'ΣV'); nah(r.eq.m, 0, 'ΣM');
});
console.log(`\n${ok} Prüfungen bestanden.`);
