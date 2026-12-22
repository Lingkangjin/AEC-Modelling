// JavaScript port of the aec_modelling equations used by the demo.
// Units follow the Python package: j [mA/cm2], T [K], P [bar abs.], w [-], V [V].
// scripts/check_site_model.mjs compares this file with the Python package.

export const R = 8.314462618;
export const F = 96485.33212;
export const KELVIN = 273.15;
export const M_KOH = 56.1056;
const Z = 2;

// --- electrolyte (Gilliam et al. 2007; Balej 1985) --------------------------
export function density(T, w) {
  const t = T - KELVIN;
  return (-0.0032 * t * t - 0.1108 * t + 1001.7) * Math.exp(0.86 * w);
}

export const molarity = (T, w) => (w * density(T, w)) / M_KOH;
export const molality = (w) => (1000 * w) / (M_KOH * (1 - w));

export function conductivity(T, w) {
  const M = molarity(T, w);
  return (
    -2.041 * M -
    0.0028 * M ** 2 +
    0.005332 * M * T +
    (207.2 * M) / T +
    0.001043 * M ** 3 -
    0.0000003 * M ** 2 * T ** 2
  );
}

const vapourPressureWater = (T) =>
  Math.exp(81.6179 - 7699.68 / T - 10.9 * Math.log(T) + 9.5891e-3 * T);

export function vapourPressure(T, w) {
  const m = molality(w);
  const a = -0.0151 * m - 1.6788e-3 * m ** 2 + 2.2588e-5 * m ** 3;
  const b = 1 - 1.2062e-3 * m + 5.6024e-4 * m ** 2 - 7.8228e-6 * m ** 3;
  return Math.exp(2.302 * a + b * Math.log(vapourPressureWater(T)));
}

export function waterActivity(T, w) {
  const m = molality(w);
  return Math.exp(-0.05192 * m + 0.003302 * m ** 2 + (3.177 * m - 2.131 * m ** 2) / T);
}

// --- thermodynamics (NIST Shomate) -------------------------------------------
const SHOMATE = {
  H2O: [-203.606, 1523.29, -3196.413, 2474.455, 3.855326, -256.5478],
  H2: [33.066178, -11.363417, 11.432816, -2.772874, -0.158558, -9.980797],
  O2: [31.32234, -20.23531, 57.86644, -36.50624, -0.007374, -8.903471],
};

function enthalpy(species, T) {
  const [A, B, C, D, E, Fs] = SHOMATE[species];
  const t = T / 1000;
  return (A * t + (B * t ** 2) / 2 + (C * t ** 3) / 3 + (D * t ** 4) / 4 - E / t + Fs) * 1000;
}

/** Thermoneutral voltage dH/(2F) [V]. */
export function thermoneutralVoltage(T) {
  const dH = enthalpy("H2", T) + 0.5 * enthalpy("O2", T) - enthalpy("H2O", T);
  return dH / (Z * F);
}

// --- electrochemistry ----------------------------------------------------------
export const empiricalReversibleVoltage = (T) =>
  1.5184 - 1.5421e-3 * T + 9.523e-5 * T * Math.log(T) + 9.84e-8 * T * T;

export function reversibleVoltage(T, P, w) {
  const pGas = Math.max(P - vapourPressure(T, w), 1e-6);
  return (
    empiricalReversibleVoltage(T) +
    ((R * T) / (Z * F)) * Math.log(pGas ** 1.5 / waterActivity(T, w))
  );
}

/**
 * Voltage breakdown of the four-parameter model (Tafel form, as published).
 * @param {number} j current density [mA/cm2]
 * @param {{delta_l:number, alpha:number, C1:number, C2:number}} p fitted parameters
 */
export function contributions(j, T, P, w, p) {
  const rev = reversibleVoltage(T, P, w);
  const ohm = (j * p.delta_l) / (conductivity(T, w) * 1000);
  const act = ((R * T) / (Z * p.alpha * F)) * (Math.log(j) - (p.C1 / T + p.C2));
  return { rev, act, ohm, cell: rev + act + ohm };
}
