#!/usr/bin/env node
// Checks that the app agrees with the analysis outputs behind the paper:
//
//   Table 2 (output/fertility_estimation.csv)    equal to 3 decimals
//   Table 3 (output/relative_summary_table.csv)  fixed model equal to 3 decimals;
//           Poisson and ZINB within random variation, since the browser and R use
//           different random number generators
//
// Run: npm run check

import { readFileSync } from 'node:fs'
import { IPUMS_COHORTS } from '../src/lib/empiricalData.js'
import { simulateKin } from '../src/lib/kinSimulator.js'
import { kinStats } from '../src/lib/statsUtils.js'

function readCSV(name) {
  const text = readFileSync(new URL(`../../output/${name}`, import.meta.url), 'utf8')
  const [header, ...rows] = text.trim().split(/\r?\n/).map(l => l.replaceAll('"', '').split(','))
  return rows.map(r => Object.fromEntries(header.map((h, i) => [h, r[i]])))
}

let failures = 0
function check(label, got, want, tolerance) {
  if (Math.abs(got - want) <= tolerance) return
  console.error(`  FAIL  ${label}: app ${got.toFixed(3)}, analysis ${want.toFixed(3)}`)
  failures++
}
const round3 = v => Number(v.toFixed(3))

// ── Table 2 ──
for (const r of readCSV('fertility_estimation.csv')) {
  const c = IPUMS_COHORTS.find(x => x.year === Number(r.Year))
  const app = r.distribution === 'fertility'
    ? { mean_data: c.empMean, mean_zinb: (1 - c.pi0) * c.mu, variance_data: c.empVariance, variance_zinb: c.zinbVariance }
    : { mean_data: c.empSiblingMean, mean_zinb: c.zinbSiblingMean, variance_data: c.empSiblingVariance, variance_zinb: c.zinbSiblingVariance }
  app.mean_poisson = app.variance_poisson = c.empMean
  for (const [col, v] of Object.entries(app)) {
    check(`Table 2 ${r.distribution} ${r.Year} ${col}`, round3(v), round3(Number(r[col])), 1e-9)
  }
}

// ── Table 3 ──
const KEYS = {
  Siblings: 'siblings', Children: 'children', AuntUncles: 'auntsUncles',
  NieceNephews: 'niecesNephews', Cousins: 'cousins',
}
const params = {
  zinb:    c => ({ mu: c.mu, theta: c.theta, pi0: c.pi0 }),
  poisson: c => ({ mu: c.empMean }),
  fixed:   c => ({ fertMean: c.empMean, sibMean: c.empSiblingMean }),
}
const cohort = year => IPUMS_COHORTS.find(c => c.year === year)
const table3 = readCSV('relative_summary_table.csv')

for (const [model, toParams] of Object.entries(params)) {
  const results = simulateKin({
    model,
    focal: toParams(cohort(1990)), parent: toParams(cohort(1970)), grandparent: toParams(cohort(1950)),
    nSim: 100000, seed: 42,
  })
  console.log(`\n${model.padEnd(14)} mean: app / analysis    variance: app / analysis`)
  for (const row of table3) {
    const { mean, variance } = kinStats(results, KEYS[row.Relative])
    const m = Number(row[`mean_${model}`]), v = Number(row[`variance_${model}`])
    const f = x => x.toFixed(3).padStart(8)
    console.log(`  ${row.Relative.padEnd(12)} ${f(mean)} / ${f(m)}       ${f(variance)} / ${f(v)}`)
    if (model === 'fixed') {
      check(`Table 3 fixed ${row.Relative} mean`, round3(mean), round3(m), 1e-9)
      check(`Table 3 fixed ${row.Relative} variance`, variance, v, 1e-9)
    } else {
      check(`Table 3 ${model} ${row.Relative} mean`, mean, m, 0.015 * m)
      check(`Table 3 ${model} ${row.Relative} variance`, variance, v, 0.03 * v)
    }
  }
}

console.log('')
if (failures > 0) {
  console.error(`${failures} check(s) failed.`)
  process.exit(1)
}
console.log('App matches Tables 2 and 3.')
