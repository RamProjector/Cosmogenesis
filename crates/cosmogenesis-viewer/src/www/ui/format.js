/** Human-readable unit formatting shared by inspector and status UI. */
export function fmtSpeed(value) {
  if (!Number.isFinite(value)) return "—";
  const mpc = 3.085677581491367e22, pc = 3.085677581491367e16, km = 1e3;
  if (value >= mpc * 0.01) return (value / mpc).toPrecision(3) + " Mpc/s";
  if (value >= pc * 0.01) return (value / pc).toPrecision(3) + " pc/s";
  if (value >= km * 0.01) return (value / km).toPrecision(3) + " km/s";
  return value.toPrecision(3) + " m/s";
}
