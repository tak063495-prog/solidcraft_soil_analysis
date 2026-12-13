//! Deterministic CSR assembly and row-equilibrated, right-preconditioned
//! restarted GMRES with ILU(0) or ILUT. No symmetry, diagonal shift or dense fallback.
use serde::{Deserialize, Serialize};
use std::{sync::Arc, time::Instant};

mod polish;
pub use polish::CoordinatePolishReport;

#[derive(Debug, thiserror::Error, Clone, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum LinearError {
    #[error("invalid sparse system: {message}")]
    Invalid { message: String },
    #[error("ILU(0) pivot failure at row {row}: scaled pivot={pivot:e}")]
    Pivot { row: usize, pivot: f64 },
    #[error("ILUT pivot failure at row {row}: scaled pivot={pivot:e}")]
    IlutPivot { row: usize, pivot: f64 },
    #[error("GMRES Arnoldi breakdown after {iterations} iterations; true residual={residual:e}")]
    Breakdown { iterations: usize, residual: f64 },
    #[error("GMRES iteration limit {iterations}; true residual={residual:e}")]
    IterationLimit { iterations: usize, residual: f64 },
    #[error("linear solve cancelled after {iterations} iterations")]
    Cancelled { iterations: usize },
}
type LinearResult<T> = std::result::Result<T, LinearError>;
fn invalid(message: &str) -> LinearError {
    LinearError::Invalid {
        message: message.into(),
    }
}

/// Exact symbolic clique for a condensed structural interface. Splitting the
/// bookkeeping into bounded blocks leaves every nonlocal attachment coupling
/// present while retaining the per-connectivity and total assembly budgets.
pub(crate) fn dense_block_connectivity(
    mut indices: Vec<usize>,
) -> impl Iterator<Item = Vec<usize>> {
    indices.sort_unstable();
    indices.dedup();
    let blocks: Arc<Vec<Vec<usize>>> =
        Arc::new(indices.chunks(128).map(<[usize]>::to_vec).collect());
    (0..blocks.len()).flat_map(move |i| {
        let blocks = Arc::clone(&blocks);
        (i..blocks.len()).map(move |j| {
            let mut rows = blocks[i].clone();
            if i != j {
                rows.extend_from_slice(&blocks[j]);
            }
            rows
        })
    })
}

#[derive(Debug, Clone)]
pub struct CsrPattern {
    n: usize,
    row_ptr: Vec<usize>,
    columns: Vec<usize>,
    diagonal: Vec<usize>,
}
impl CsrPattern {
    /// Full element connectivity, including constrained/tied DOF reduction.
    /// Duplicate DOFs are allowed here; numerical contributions are still added.
    pub fn from_connectivity(
        n: usize,
        elements: impl IntoIterator<Item = Vec<usize>>,
    ) -> LinearResult<Arc<Self>> {
        if n == 0 || n > 1_000_000 {
            return Err(invalid("dimension must be in 1..=1000000"));
        }
        let mut rows: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
        let mut contributions = 0usize;
        for mut indices in elements {
            contributions = contributions
                .checked_add(indices.len().saturating_mul(indices.len()))
                .ok_or_else(|| invalid("symbolic assembly budget overflow"))?;
            if indices.len() > 256 || contributions > 200_000_000 {
                return Err(invalid("symbolic connectivity/assembly budget exceeded"));
            }
            if indices.iter().any(|&i| i >= n) {
                return Err(invalid("connectivity references an unknown DOF"));
            }
            indices.sort_unstable();
            indices.dedup();
            for &i in &indices {
                rows[i].extend(&indices);
            }
        }
        let mut row_ptr = vec![0];
        let mut columns = Vec::new();
        let mut diagonal = Vec::with_capacity(n);
        for (i, row) in rows.iter_mut().enumerate() {
            row.sort_unstable();
            row.dedup();
            let local = row
                .binary_search(&i)
                .map_err(|_| invalid("missing diagonal"))?;
            diagonal.push(columns.len() + local);
            columns.extend(row.iter().copied());
            if columns.len() > 100_000_000 {
                return Err(invalid("CSR nonzero budget exceeded"));
            }
            row_ptr.push(columns.len());
        }
        Ok(Arc::new(Self {
            n,
            row_ptr,
            columns,
            diagonal,
        }))
    }
    pub fn dimension(&self) -> usize {
        self.n
    }
    pub fn nonzeros(&self) -> usize {
        self.columns.len()
    }
    pub fn storage_bytes(&self) -> usize {
        (self.row_ptr.len() + self.columns.len() + self.diagonal.len()) * size_of::<usize>()
    }
}

/// Pattern-bound offsets in the original numerical contribution order.
/// The cursor still checks each row/column, finite input and finite sum.
pub(crate) struct CsrAssemblyPlan {
    pattern: Arc<CsrPattern>,
    slots: Vec<usize>,
}

impl CsrPattern {
    pub(crate) fn compile_assembly(
        self: &Arc<Self>,
        entries: &[(usize, usize)],
    ) -> LinearResult<CsrAssemblyPlan> {
        let mut slots = Vec::with_capacity(entries.len());
        for &(row, col) in entries {
            if row >= self.n || col >= self.n {
                return Err(invalid("out-of-range compiled assembly contribution"));
            }
            let start = self.row_ptr[row];
            let end = self.row_ptr[row + 1];
            let offset = self.columns[start..end]
                .binary_search(&col)
                .map_err(|_| invalid("compiled assembly contribution outside symbolic pattern"))?;
            slots.push(start + offset);
        }
        Ok(CsrAssemblyPlan {
            pattern: Arc::clone(self),
            slots,
        })
    }
}

pub(crate) struct CsrAssemblyCursor<'a> {
    matrix: &'a mut CsrMatrix,
    plan: &'a CsrAssemblyPlan,
    position: usize,
}

impl CsrAssemblyCursor<'_> {
    pub(crate) fn add(&mut self, row: usize, col: usize, value: f64) -> LinearResult<()> {
        let p = &self.matrix.pattern;
        if row >= p.n || col >= p.n || !value.is_finite() {
            return Err(invalid("out-of-range/non-finite assembly contribution"));
        }
        let index = *self
            .plan
            .slots
            .get(self.position)
            .ok_or_else(|| invalid("compiled assembly has extra contributions"))?;
        if index < p.row_ptr[row]
            || index >= p.row_ptr[row + 1]
            || p.columns.get(index) != Some(&col)
        {
            return Err(invalid("compiled assembly row/column sequence changed"));
        }
        let current = self
            .matrix
            .values
            .get_mut(index)
            .ok_or_else(|| invalid("compiled assembly offset out of range"))?;
        let next = *current + value;
        if !next.is_finite() {
            return Err(invalid("non-finite assembled value"));
        }
        *current = next;
        self.position += 1;
        Ok(())
    }

    pub(crate) fn finish(self) -> LinearResult<()> {
        if self.position != self.plan.slots.len() {
            return Err(invalid("compiled assembly has missing contributions"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct CsrMatrix {
    pattern: Arc<CsrPattern>,
    values: Vec<f64>,
}
impl CsrMatrix {
    pub(crate) fn assembly_cursor<'a>(
        &'a mut self,
        plan: &'a CsrAssemblyPlan,
    ) -> LinearResult<CsrAssemblyCursor<'a>> {
        if !Arc::ptr_eq(&self.pattern, &plan.pattern) {
            return Err(invalid("compiled assembly belongs to another pattern"));
        }
        Ok(CsrAssemblyCursor {
            matrix: self,
            plan,
            position: 0,
        })
    }
    pub fn zeros(pattern: Arc<CsrPattern>) -> Self {
        let values = vec![0.; pattern.nonzeros()];
        Self { pattern, values }
    }
    pub fn pattern(&self) -> &CsrPattern {
        &self.pattern
    }
    pub fn values(&self) -> &[f64] {
        &self.values
    }
    pub fn row_ptr(&self) -> &[usize] {
        &self.pattern.row_ptr
    }
    pub fn columns(&self) -> &[usize] {
        &self.pattern.columns
    }
    pub fn add(&mut self, row: usize, col: usize, value: f64) -> LinearResult<()> {
        if row >= self.pattern.n || col >= self.pattern.n || !value.is_finite() {
            return Err(invalid("out-of-range/non-finite assembly contribution"));
        }
        let start = self.pattern.row_ptr[row];
        let end = self.pattern.row_ptr[row + 1];
        let index = self.pattern.columns[start..end]
            .binary_search(&col)
            .map_err(|_| invalid("assembly contribution outside symbolic pattern"))?
            + start;
        let next = self.values[index] + value;
        if !next.is_finite() {
            return Err(invalid("non-finite assembled value"));
        }
        self.values[index] = next;
        Ok(())
    }
    pub fn matvec(&self, x: &[f64]) -> LinearResult<Vec<f64>> {
        if x.len() != self.pattern.n || !x.iter().all(|x| x.is_finite()) {
            return Err(invalid("invalid matvec input"));
        }
        let mut y = vec![0.; x.len()];
        self.multiply_into(x, &mut y);
        if !y.iter().all(|x| x.is_finite()) {
            return Err(invalid("matvec overflow"));
        }
        Ok(y)
    }
    fn multiply_into(&self, x: &[f64], out: &mut [f64]) {
        for (i, y) in out.iter_mut().enumerate() {
            *y = (self.pattern.row_ptr[i]..self.pattern.row_ptr[i + 1])
                .map(|p| self.values[p] * x[self.pattern.columns[p]])
                .sum();
        }
    }
    pub fn storage_bytes(&self) -> usize {
        self.pattern.storage_bytes() + self.values.len() * size_of::<f64>()
    }
    /// Temporary zero-increment coordinates, preserving the sparse pattern.
    /// The caller must still check the original force equations.
    pub(crate) fn zero_increment_gauges(
        &self,
        indices: &[usize],
        diagonal: f64,
    ) -> LinearResult<Self> {
        if !diagonal.is_finite() || diagonal <= 0. || indices.iter().any(|&i| i >= self.pattern.n) {
            return Err(invalid("invalid zero-increment gauge"));
        }
        let mut pinned = vec![false; self.pattern.n];
        for &i in indices {
            if pinned[i] {
                return Err(invalid("duplicate zero-increment gauge"));
            }
            pinned[i] = true;
        }
        let mut result = self.clone();
        for i in 0..self.pattern.n {
            for p in self.pattern.row_ptr[i]..self.pattern.row_ptr[i + 1] {
                if pinned[i] || pinned[self.pattern.columns[p]] {
                    result.values[p] = 0.;
                }
            }
            if pinned[i] {
                result.values[self.pattern.diagonal[i]] = diagonal;
            }
        }
        Ok(result)
    }
    pub fn true_residual(&self, x: &[f64], b: &[f64]) -> LinearResult<f64> {
        if b.len() != self.pattern.n || !b.iter().all(|v| v.is_finite()) {
            return Err(invalid("invalid right-hand side"));
        }
        let ax = self.matvec(x)?;
        let residual: Vec<_> = b.iter().zip(ax).map(|(b, a)| b - a).collect();
        Ok(norm(&residual) / norm(b).max(f64::MIN_POSITIVE))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GmresOptions {
    pub restart: usize,
    pub maximum_iterations: usize,
    pub pivot_tolerance: f64,
    /// Explicit opt-in. Omission preserves the legacy ILU(0) path and JSON.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ilut: Option<IlutOptions>,
    /// With ILUT configured, use ILU(0) for this many full restart cycles first.
    /// The switch keeps the current iterate and the original iteration budget.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ilut_after_restarts: Option<usize>,
    /// After this many full restart cycles, form the residual on the original
    /// rows with compensated products and sums. Apply each Krylov correction
    /// to the previous iterate in one addition. Independent of the ILU choice.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub compensate_after_restarts: Option<usize>,
    /// Try four guarded coordinate sweeps once, on the first sampled
    /// compensated candidate that fails the ordinary true-residual check.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub coordinate_polish: bool,
}
impl Default for GmresOptions {
    fn default() -> Self {
        Self {
            restart: 60,
            maximum_iterations: 3000,
            pivot_tolerance: 1e-14,
            ilut: None,
            ilut_after_restarts: None,
            compensate_after_restarts: None,
            coordinate_polish: false,
        }
    }
}
impl GmresOptions {
    pub fn validate(&self) -> LinearResult<()> {
        if let Some(ilut) = &self.ilut {
            ilut.validate()?;
        }
        if self.coordinate_polish && self.compensate_after_restarts.is_none() {
            return Err(invalid(
                "coordinate_polish requires compensate_after_restarts",
            ));
        }
        if let Some(cycles) = self.ilut_after_restarts
            && (self.ilut.is_none()
                || cycles == 0
                || cycles
                    .checked_mul(self.restart)
                    .is_none_or(|k| k >= self.maximum_iterations))
        {
            return Err(invalid(
                "ilut_after_restarts requires ILUT and positive cycles leaving iterations for ILUT",
            ));
        }
        if let Some(cycles) = self.compensate_after_restarts
            && (cycles == 0
                || cycles
                    .checked_mul(self.restart)
                    .is_none_or(|k| k >= self.maximum_iterations))
        {
            return Err(invalid(
                "compensate_after_restarts requires positive cycles leaving iterations for refinement",
            ));
        }
        if self.restart == 0
            || self.restart > 500
            || self.maximum_iterations == 0
            || self.maximum_iterations > 1_000_000
            || !self.pivot_tolerance.is_finite()
            || !(1e-16..=1e-6).contains(&self.pivot_tolerance)
        {
            return Err(invalid(
                "invalid restart, iteration limit or ILU pivot threshold",
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(tag = "method", rename_all = "snake_case", deny_unknown_fields)]
pub enum LinearSolver {
    #[default]
    DenseLu,
    SparseGmresIlu0 {
        options: GmresOptions,
    },
}
impl LinearSolver {
    pub fn is_dense(&self) -> bool {
        matches!(self, Self::DenseLu)
    }
    pub fn validate(&self) -> LinearResult<()> {
        if let Self::SparseGmresIlu0 { options } = self {
            options.validate()?;
        }
        Ok(())
    }
    pub fn uses_ilut(&self) -> bool {
        matches!(self, Self::SparseGmresIlu0 { options } if options.ilut.is_some())
    }
    pub fn uses_compensated_restarts(&self) -> bool {
        matches!(self, Self::SparseGmresIlu0 { options } if options.compensate_after_restarts.is_some())
    }
    pub fn dimension_limit(&self) -> usize {
        if self.is_dense() { 2000 } else { 300_000 }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinearReport {
    pub method: String,
    pub dimension: usize,
    pub stored_nonzeros: usize,
    pub iterations: usize,
    pub restarts: usize,
    /// Original-system residual norm when requested by the coordinate polish route.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub true_absolute_residual: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coordinate_polish: Option<Box<CoordinatePolishReport>>,
    pub true_relative_residual: f64,
    pub matrix_storage_bytes: usize,
    /// Explicitly allocated solve arrays, excluding matrix and allocator overhead.
    pub workspace_storage_bytes: usize,
    pub elapsed_seconds: f64,
}

struct Ilu0<'a> {
    pattern: &'a CsrPattern,
    factors: Vec<f64>,
}
impl<'a> Ilu0<'a> {
    fn factor(matrix: &'a CsrMatrix, threshold: f64) -> LinearResult<Self> {
        let p = &matrix.pattern;
        let mut values = matrix.values.clone();
        for i in 0..p.n {
            for ij in p.row_ptr[i]..p.diagonal[i] {
                let j = p.columns[ij];
                let pivot = values[p.diagonal[j]];
                if !pivot.is_finite() || pivot.abs() < threshold {
                    return Err(LinearError::Pivot { row: j, pivot });
                }
                let multiplier = values[ij] / pivot;
                values[ij] = multiplier;
                for jk in p.diagonal[j] + 1..p.row_ptr[j + 1] {
                    let col = p.columns[jk];
                    if let Ok(index) = p.columns[ij + 1..p.row_ptr[i + 1]].binary_search(&col) {
                        let ik = ij + 1 + index;
                        values[ik] -= multiplier * values[jk];
                    }
                }
            }
            let pivot = values[p.diagonal[i]];
            if !pivot.is_finite() || pivot.abs() < threshold {
                return Err(LinearError::Pivot { row: i, pivot });
            }
        }
        if !values.iter().all(|v| v.is_finite()) {
            return Err(invalid("ILU factor overflow"));
        }
        Ok(Self {
            pattern: p,
            factors: values,
        })
    }
    fn apply(&self, rhs: &[f64]) -> LinearResult<Vec<f64>> {
        let p = self.pattern;
        let mut x = rhs.to_vec();
        for i in 0..p.n {
            for ij in p.row_ptr[i]..p.diagonal[i] {
                x[i] -= self.factors[ij] * x[p.columns[ij]];
            }
        }
        for i in (0..p.n).rev() {
            for ij in p.diagonal[i] + 1..p.row_ptr[i + 1] {
                x[i] -= self.factors[ij] * x[p.columns[ij]];
            }
            x[i] /= self.factors[p.diagonal[i]];
        }
        if !x.iter().all(|v| v.is_finite()) {
            return Err(invalid("ILU triangular solve overflow"));
        }
        Ok(x)
    }
}

/// Natural-order, dual-threshold ILUT. `fill_limit` caps EACH strict L/U
/// row, excluding the diagonal. No permutations, pivot replacement or shifts.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IlutOptions {
    pub drop_tolerance: f64,
    pub fill_limit: usize,
}
impl IlutOptions {
    pub fn validate(&self) -> LinearResult<()> {
        if !self.drop_tolerance.is_finite()
            || !(0.0..=1.0).contains(&self.drop_tolerance)
            || !(1..=4096).contains(&self.fill_limit)
        {
            return Err(invalid(
                "ILUT requires finite drop_tolerance in [0,1] and fill_limit in 1..=4096",
            ));
        }
        Ok(())
    }
}

struct Ilut {
    lower: Vec<Vec<(usize, f64)>>,
    upper: Vec<Vec<(usize, f64)>>,
    diagonal: Vec<f64>,
}

/// Reuse one sparse accumulator across rows. Membership is distinct from
/// a numerical zero: elimination can cancel a column and fill it again.
struct IlutRow {
    values: Vec<Option<f64>>,
    lower: std::collections::BinaryHeap<std::cmp::Reverse<usize>>,
    upper: Vec<usize>,
}

impl IlutRow {
    fn new(n: usize) -> Self {
        Self {
            values: vec![None; n],
            lower: Default::default(),
            upper: Vec::new(),
        }
    }

    #[inline]
    fn entry(&mut self, row: usize, column: usize) -> &mut f64 {
        let slot = &mut self.values[column];
        if slot.is_none() {
            if column < row {
                self.lower.push(std::cmp::Reverse(column));
            } else if column > row {
                self.upper.push(column);
            }
        }
        slot.get_or_insert(0.)
    }
}

impl Ilut {
    fn factor(
        matrix: &CsrMatrix,
        threshold: f64,
        options: &IlutOptions,
        cancelled: &impl Fn() -> bool,
    ) -> LinearResult<Self> {
        options.validate()?;
        let p = &matrix.pattern;
        let mut result = Self {
            lower: Vec::with_capacity(p.n),
            upper: Vec::with_capacity(p.n),
            diagonal: Vec::with_capacity(p.n),
        };
        let mut entries = 0usize;
        let mut row = IlutRow::new(p.n);
        for i in 0..p.n {
            if cancelled() {
                return Err(LinearError::Cancelled { iterations: 0 });
            }
            let range = p.row_ptr[i]..p.row_ptr[i + 1];
            // Original equilibrated row mean, fixed before elimination.
            let drop = options.drop_tolerance
                * matrix.values[range.clone()]
                    .iter()
                    .map(|x| x.abs())
                    .sum::<f64>()
                / range.len() as f64;
            for k in range {
                *row.entry(i, p.columns[k]) = matrix.values[k];
            }
            let mut lower = Vec::new();
            // Newly filled lower columns participate in the same increasing
            // pivot order. Entries in U[j] all have k > j, so a popped column
            // cannot be touched again in this row.
            while let Some(std::cmp::Reverse(j)) = row.lower.pop() {
                let value = row.values[j].take().expect("queued lower column");
                if !value.is_finite() {
                    return Err(invalid("ILUT elimination overflow"));
                }
                // First threshold drops small working-row entries. Multipliers
                // are then subject to the same dimensionless drop tolerance.
                if value.abs() <= drop {
                    continue;
                }
                let multiplier = value / result.diagonal[j];
                if !multiplier.is_finite() {
                    return Err(invalid("ILUT multiplier overflow"));
                }
                if multiplier.abs() <= options.drop_tolerance {
                    continue;
                }
                lower.push((j, multiplier));
                for &(k, u) in &result.upper[j] {
                    *row.entry(i, k) -= multiplier * u;
                }
            }
            let pivot = row.values[i].take().unwrap_or(0.);
            if !pivot.is_finite() || pivot.abs() < threshold {
                return Err(LinearError::IlutPivot { row: i, pivot });
            }
            let mut upper = Vec::new();
            for k in row.upper.drain(..) {
                let value = row.values[k].take().expect("queued upper column");
                if !value.is_finite() {
                    return Err(invalid("ILUT factor overflow"));
                }
                if value.abs() > drop {
                    upper.push((k, value));
                }
            }
            Self::retain_largest(&mut lower, options.fill_limit);
            Self::retain_largest(&mut upper, options.fill_limit);
            entries += lower.len() + upper.len() + 1;
            if entries > 50_000_000 {
                return Err(invalid("ILUT factor storage exceeds 50000000 entries"));
            }
            result.lower.push(lower);
            result.upper.push(upper);
            result.diagonal.push(pivot);
        }
        Ok(result)
    }
    fn retain_largest(row: &mut Vec<(usize, f64)>, limit: usize) {
        if row.len() > limit {
            // The column breaks magnitude ties, so selection keeps exactly
            // the same set as a full sort, independent of insertion order.
            row.select_nth_unstable_by(limit, |a, b| {
                b.1.abs().total_cmp(&a.1.abs()).then(a.0.cmp(&b.0))
            });
            row.truncate(limit);
        }
        row.shrink_to_fit();
        row.sort_unstable_by_key(|e| e.0);
    }
    fn storage_bytes(&self) -> usize {
        (self.lower.capacity() + self.upper.capacity()) * size_of::<Vec<(usize, f64)>>()
            + self
                .lower
                .iter()
                .chain(&self.upper)
                .map(|row| row.capacity() * size_of::<(usize, f64)>())
                .sum::<usize>()
            + self.diagonal.capacity() * size_of::<f64>()
    }
    fn apply(&self, rhs: &[f64]) -> LinearResult<Vec<f64>> {
        let mut x = rhs.to_vec();
        for (i, row) in self.lower.iter().enumerate() {
            for &(j, v) in row {
                x[i] -= v * x[j];
            }
        }
        for (i, row) in self.upper.iter().enumerate().rev() {
            for &(j, v) in row {
                x[i] -= v * x[j];
            }
            x[i] /= self.diagonal[i];
        }
        if !x.iter().all(|v| v.is_finite()) {
            return Err(invalid("ILUT triangular solve overflow"));
        }
        Ok(x)
    }
}

enum Preconditioner<'a> {
    Ilu0(Ilu0<'a>),
    Ilut(Ilut),
}
impl Preconditioner<'_> {
    fn apply(&self, rhs: &[f64]) -> LinearResult<Vec<f64>> {
        match self {
            Self::Ilu0(p) => p.apply(rhs),
            Self::Ilut(p) => p.apply(rhs),
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn norm(a: &[f64]) -> f64 {
    let scale = a.iter().map(|x| x.abs()).fold(0., f64::max);
    if scale == 0. {
        0.
    } else {
        scale * a.iter().map(|x| (x / scale).powi(2)).sum::<f64>().sqrt()
    }
}
// Recompute b - Ax before row equilibration. Recover the product rounding
// error with an FMA, and the addition error with TwoSum. Division by the
// same row maximum as the main solve keeps this vector in the scaled space.
// This is only a search direction. Acceptance still uses true_residual.
fn compensated_residual(
    matrix: &CsrMatrix,
    rhs: &[f64],
    x: &[f64],
    out: &mut [f64],
) -> LinearResult<()> {
    for (i, value) in out.iter_mut().enumerate() {
        let (residual, maximum) = compensated_entry(matrix, rhs[i], i, x);
        *value = residual / maximum;
        if !value.is_finite() {
            return Err(invalid("non-finite compensated restart residual"));
        }
    }
    Ok(())
}

fn compensated_entry(matrix: &CsrMatrix, rhs: f64, i: usize, x: &[f64]) -> (f64, f64) {
    let mut hi = rhs;
    let mut lo = 0.;
    let mut maximum: f64 = 0.;
    for p in matrix.row_ptr()[i]..matrix.row_ptr()[i + 1] {
        let a = -matrix.values()[p];
        let u = x[matrix.columns()[p]];
        maximum = maximum.max(a.abs());
        let product = a * u;
        let sum = hi + product;
        let z = sum - hi;
        lo += ((hi - (sum - z)) + (product - z)) + a.mul_add(u, -product);
        hi = sum;
    }
    (hi + lo, maximum)
}

fn candidate(
    base: &[f64],
    z: &[Vec<f64>],
    h: &[Vec<f64>],
    g: &[f64],
    m: usize,
    compensate: bool,
) -> LinearResult<Vec<f64>> {
    let mut y = g[..m].to_vec();
    for i in (0..m).rev() {
        for j in i + 1..m {
            y[i] -= h[i][j] * y[j];
        }
        if h[i][i].abs() < f64::MIN_POSITIVE {
            return Err(invalid("singular GMRES Hessenberg factor"));
        }
        y[i] /= h[i][i];
    }
    let mut x = if compensate {
        vec![0.; base.len()]
    } else {
        base.to_vec()
    };
    for j in 0..m {
        for (i, value) in x.iter_mut().enumerate() {
            *value += z[j][i] * y[j];
        }
    }
    if compensate {
        for (value, previous) in x.iter_mut().zip(base) {
            *value += previous;
        }
    }
    Ok(x)
}

pub fn gmres_ilu0(
    matrix: &CsrMatrix,
    rhs: &[f64],
    tolerance: f64,
    options: &GmresOptions,
) -> LinearResult<(Vec<f64>, LinearReport)> {
    gmres_ilu0_with_cancel(matrix, rhs, tolerance, options, || false)
}

pub fn gmres_ilu0_with_cancel(
    matrix: &CsrMatrix,
    rhs: &[f64],
    tolerance: f64,
    options: &GmresOptions,
    cancelled: impl Fn() -> bool,
) -> LinearResult<(Vec<f64>, LinearReport)> {
    gmres_ilu0_a01_residual_observed(matrix, rhs, tolerance, options, cancelled, &mut |_, _| {})
}

/// Read-only samples at the existing true-residual checks; no extra iteration,
/// changed stopping test, preconditioner, or fallback. Used only when invoked.
pub fn gmres_ilu0_a01_residual_observed(
    matrix: &CsrMatrix,
    rhs: &[f64],
    tolerance: f64,
    options: &GmresOptions,
    cancelled: impl Fn() -> bool,
    sample: &mut impl FnMut(usize, f64),
) -> LinearResult<(Vec<f64>, LinearReport)> {
    let started = Instant::now();
    options.validate()?;
    let n = matrix.pattern.n;
    if rhs.len() != n
        || !rhs.iter().chain(&matrix.values).all(|v| v.is_finite())
        || !tolerance.is_finite()
        || !(1e-15..=1e-2).contains(&tolerance)
    {
        return Err(invalid(
            "non-finite/dimension mismatch/invalid relative tolerance",
        ));
    }
    if cancelled() {
        return Err(LinearError::Cancelled { iterations: 0 });
    }
    let mut x = vec![0.; n];
    let bnorm = norm(rhs);
    if !bnorm.is_finite() {
        return Err(invalid("right-hand side norm overflow"));
    }
    let restart = options.restart.min(n).min(options.maximum_iterations);
    let report = |iterations,
                  restarts,
                  residual,
                  factor_bytes,
                  polish: Option<Box<CoordinatePolishReport>>| LinearReport {
        method: match options.ilut_after_restarts {
            Some(limit) if restarts >= limit => "csr_gmres_ilu0_then_ilut",
            None if options.ilut.is_some() => "csr_gmres_ilut",
            _ => "csr_gmres_ilu0",
        }
        .into(),
        dimension: n,
        stored_nonzeros: matrix.values.len(),
        iterations,
        restarts,
        true_absolute_residual: None,
        true_relative_residual: residual,
        matrix_storage_bytes: matrix.storage_bytes(),
        workspace_storage_bytes: (matrix.values.len()
            + (2 * restart + 12) * n
            + (restart + 1) * restart
            + 4 * restart
            + 1)
            * size_of::<f64>()
            + factor_bytes
            + polish.as_deref().map_or(0, |p| p.workspace_bytes(matrix)),
        coordinate_polish: polish,
        elapsed_seconds: started.elapsed().as_secs_f64(),
    };
    if bnorm == 0. {
        return Ok((
            x,
            report(0, 0, 0., matrix.values.len() * size_of::<f64>(), None),
        ));
    }
    // Row equilibration changes only the preconditioned system. Acceptance is
    // always checked using the original A and b, with no diagonal regularization.
    let mut scaled = matrix.clone();
    let mut b = rhs.to_vec();
    for (i, bi) in b.iter_mut().enumerate() {
        let range = matrix.pattern.row_ptr[i]..matrix.pattern.row_ptr[i + 1];
        let maximum = matrix.values[range.clone()]
            .iter()
            .map(|v| v.abs())
            .fold(0., f64::max);
        if maximum == 0. {
            return Err(LinearError::Pivot { row: i, pivot: 0. });
        }
        for j in range {
            scaled.values[j] /= maximum;
        }
        *bi /= maximum;
    }
    if !b.iter().all(|x| x.is_finite()) {
        return Err(invalid("row scaling overflow"));
    }
    let mut ilu = match (&options.ilut, options.ilut_after_restarts) {
        (Some(ilut), None) => Preconditioner::Ilut(Ilut::factor(
            &scaled,
            options.pivot_tolerance,
            ilut,
            &cancelled,
        )?),
        _ => Preconditioner::Ilu0(Ilu0::factor(&scaled, options.pivot_tolerance)?),
    };
    let mut factor_bytes = match &ilu {
        Preconditioner::Ilu0(_) => matrix.values.len() * size_of::<f64>(),
        Preconditioner::Ilut(p) => p.storage_bytes(),
    };
    let mut iterations = 0;
    let mut cycles = 0;
    let mut try_polish = options.coordinate_polish;
    let mut polish = None;
    loop {
        if cancelled() {
            return Err(LinearError::Cancelled { iterations });
        }
        let mut r = vec![0.; n];
        let compensate = options
            .compensate_after_restarts
            .is_some_and(|after| cycles >= after);
        if compensate {
            compensated_residual(matrix, rhs, &x, &mut r)?;
        } else {
            scaled.multiply_into(&x, &mut r);
            for i in 0..n {
                r[i] = b[i] - r[i];
            }
        }
        let beta = norm(&r);
        let residual = matrix.true_residual(&x, rhs)?;
        sample(iterations, residual);
        if residual <= tolerance {
            return Ok((
                x,
                report(iterations, cycles, residual, factor_bytes, polish),
            ));
        }
        if iterations >= options.maximum_iterations {
            return Err(LinearError::IterationLimit {
                iterations,
                residual,
            });
        }
        if beta == 0. || !beta.is_finite() {
            return Err(LinearError::Breakdown {
                iterations,
                residual,
            });
        }
        // At a restart the previous Krylov basis has been discarded. Replace
        // the factor only here, after testing convergence on the original A,b.
        if options.ilut_after_restarts == Some(cycles) {
            drop(ilu);
            let factor = Ilut::factor(
                &scaled,
                options.pivot_tolerance,
                options.ilut.as_ref().expect("validated ILUT schedule"),
                &cancelled,
            )
            .map_err(|error| match error {
                LinearError::Cancelled { .. } => LinearError::Cancelled { iterations },
                other => other,
            })?;
            factor_bytes = factor_bytes.max(factor.storage_bytes());
            ilu = Preconditioner::Ilut(factor);
        }
        let mut v = vec![r.iter().map(|r| r / beta).collect::<Vec<_>>()];
        let mut z = Vec::with_capacity(restart);
        let mut h = vec![vec![0.; restart]; restart + 1];
        let mut cs = vec![0.; restart];
        let mut sn = vec![0.; restart];
        let mut g = vec![0.; restart + 1];
        g[0] = beta;
        for j in 0..restart {
            if cancelled() {
                return Err(LinearError::Cancelled { iterations });
            }
            z.push(ilu.apply(&v[j])?);
            let mut w = vec![0.; n];
            scaled.multiply_into(&z[j], &mut w);
            let wnorm = norm(&w);
            // Twice modified Gram-Schmidt avoids accepting an optimistic
            // recursive residual when Arnoldi vectors lose orthogonality.
            for _ in 0..2 {
                for i in 0..=j {
                    let projection = dot(&v[i], &w);
                    h[i][j] += projection;
                    for (wi, vi) in w.iter_mut().zip(&v[i]) {
                        *wi -= projection * vi;
                    }
                }
            }
            let next_norm = norm(&w);
            h[j + 1][j] = next_norm;
            let breakdown = next_norm <= 1e-14 * wnorm.max(f64::MIN_POSITIVE);
            if !breakdown {
                v.push(w.iter().map(|w| w / next_norm).collect());
            }
            for i in 0..j {
                let a = h[i][j];
                let b = h[i + 1][j];
                h[i][j] = cs[i] * a + sn[i] * b;
                h[i + 1][j] = -sn[i] * a + cs[i] * b;
            }
            let rho = h[j][j].hypot(h[j + 1][j]);
            if rho == 0. || !rho.is_finite() {
                return Err(LinearError::Breakdown {
                    iterations,
                    residual,
                });
            }
            cs[j] = h[j][j] / rho;
            sn[j] = h[j + 1][j] / rho;
            h[j][j] = rho;
            h[j + 1][j] = 0.;
            g[j + 1] = -sn[j] * g[j];
            g[j] *= cs[j];
            iterations += 1;
            let end_cycle = j + 1 == restart || iterations == options.maximum_iterations;
            // The Hessenberg estimate is only an early-check trigger.
            if g[j + 1].abs() <= tolerance * norm(&b)
                || end_cycle
                || breakdown
                || iterations % 10 == 0
            {
                let mut next = candidate(&x, &z, &h, &g, j + 1, compensate)?;
                let mut true_residual = matrix.true_residual(&next, rhs)?;
                if try_polish && compensate && true_residual > tolerance {
                    try_polish = false;
                    polish = polish::Polish {
                        matrix,
                        rhs,
                        iteration: iterations,
                        tolerance,
                    }
                    .apply(&mut next, true_residual, &cancelled)?;
                    if polish.as_ref().is_some_and(|p| p.used) {
                        true_residual = matrix.true_residual(&next, rhs)?;
                    }
                }
                sample(iterations, true_residual);
                if true_residual <= tolerance {
                    return Ok((
                        next,
                        report(iterations, cycles, true_residual, factor_bytes, polish),
                    ));
                }
                if breakdown {
                    return Err(LinearError::Breakdown {
                        iterations,
                        residual: true_residual,
                    });
                }
                if end_cycle {
                    x = next;
                    break;
                }
            }
        }
        cycles += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::{DMatrix, DVector};

    #[test]
    fn compensated_restart_recovers_both_product_and_sum_rounding() -> LinearResult<()> {
        let tiny = 2f64.powi(-27);
        let a = from_dense(&DMatrix::from_row_slice(
            3,
            3,
            &[1., tiny * tiny, -1., 0., 1. + tiny, 0., 0., 0., 0.5],
        ))?;
        let x = [1., 1. - tiny, 1.];
        let rhs = [0., 1., 0.25];
        // (1 + tiny) * (1 - tiny) rounds to 1. The first row loses
        // the middle term when adding it to 1 before cancellation.
        assert_eq!(a.matvec(&x)?, [0., 1., 0.5]);
        let mut residual = [0.; 3];
        compensated_residual(&a, &rhs, &x, &mut residual)?;
        assert_eq!(
            residual,
            [-tiny * tiny * (1. - tiny), tiny * tiny / (1. + tiny), -0.5,]
        );
        Ok(())
    }

    #[test]
    fn compensated_candidate_applies_the_whole_update_once() -> LinearResult<()> {
        let base = [1.];
        let z = [vec![1.], vec![1.]];
        let h = [vec![1., 0.], vec![0., 1.]];
        let g = [f64::EPSILON / 2.; 2];
        assert_eq!(candidate(&base, &z, &h, &g, 2, false)?, [1.]);
        assert_eq!(candidate(&base, &z, &h, &g, 2, true)?, [1. + f64::EPSILON]);
        Ok(())
    }

    #[test]
    fn compensated_restart_preserves_the_prefix_budget_and_stop_test() -> LinearResult<()> {
        let a = from_dense(&DMatrix::from_fn(25, 25, |i, j| {
            match (i / 5).abs_diff(j / 5) + (i % 5).abs_diff(j % 5) {
                0 => 4.,
                1 => -1.,
                _ => 0.,
            }
        }))?;
        let rhs: Vec<f64> = (0..25).map(|i| (i as f64 + 0.5).sqrt()).collect();
        let mut opts = GmresOptions {
            restart: 2,
            maximum_iterations: 60,
            ..Default::default()
        };
        let run = |options: &GmresOptions, samples: &mut Vec<(usize, f64)>| {
            gmres_ilu0_a01_residual_observed(&a, &rhs, 1e-12, options, || false, &mut |i, r| {
                samples.push((i, r))
            })
        };
        let mut baseline = vec![];
        run(&opts, &mut baseline)?;
        opts.compensate_after_restarts = Some(2);
        let mut samples = vec![];
        let (x, report) = run(&opts, &mut samples)?;
        assert_eq!(samples[..5], baseline[..5]);
        assert_eq!(samples[4].0, 4);
        assert!(report.iterations > 4 && report.iterations <= 60);
        assert_eq!(a.true_residual(&x, &rhs)?, report.true_relative_residual);
        assert!(report.true_relative_residual <= 1e-12);
        assert_eq!(report.method, "csr_gmres_ilu0");
        opts.maximum_iterations = 5;
        assert!(matches!(
            run(&opts, &mut vec![]),
            Err(LinearError::IterationLimit { iterations: 5, .. })
        ));
        opts.ilut = Some(IlutOptions {
            drop_tolerance: 0.,
            fill_limit: 25,
        });
        opts.ilut_after_restarts = Some(2);
        let (x, report) = run(&opts, &mut vec![])?;
        assert_eq!((report.iterations, report.restarts), (5, 2));
        assert_eq!(report.method, "csr_gmres_ilu0_then_ilut");
        assert_eq!(a.true_residual(&x, &rhs)?, report.true_relative_residual);
        Ok(())
    }

    // Slow ordered-map reference for finite, strictly diagonally dominant inputs.
    // Keep its full sort and its accumulator independent of IlutRow.
    fn ordered_ilut(a: &CsrMatrix, options: &IlutOptions) -> Ilut {
        let mut expected = Ilut {
            lower: vec![],
            upper: vec![],
            diagonal: vec![],
        };
        for i in 0..a.pattern.n {
            let range = a.row_ptr()[i]..a.row_ptr()[i + 1];
            let drop = options.drop_tolerance
                * a.values()[range.clone()]
                    .iter()
                    .map(|v| v.abs())
                    .sum::<f64>()
                / range.len() as f64;
            let mut row = range
                .map(|k| (a.columns()[k], a.values()[k]))
                .collect::<std::collections::BTreeMap<_, _>>();
            let mut lower = vec![];
            while row.first_key_value().is_some_and(|(&j, _)| j < i) {
                let (j, x) = row.pop_first().unwrap();
                if x.abs() <= drop {
                    continue;
                }
                let multiplier = x / expected.diagonal[j];
                if multiplier.abs() <= options.drop_tolerance {
                    continue;
                }
                lower.push((j, multiplier));
                for &(k, u) in &expected.upper[j] {
                    *row.entry(k).or_insert(0.) -= multiplier * u;
                }
            }
            expected.diagonal.push(row.remove(&i).unwrap());
            let mut upper = row
                .into_iter()
                .filter(|(_, v)| v.abs() > drop)
                .collect::<Vec<_>>();
            for entries in [&mut lower, &mut upper] {
                entries.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then(a.0.cmp(&b.0)));
                entries.truncate(options.fill_limit);
                entries.sort_by_key(|p| p.0);
            }
            expected.lower.push(lower);
            expected.upper.push(upper);
        }
        expected
    }

    #[test]
    fn ilut_sparse_fill_matches_ordered_elimination_bit_for_bit() -> LinearResult<()> {
        for n in [1, 5, 31, 64] {
            let pattern = CsrPattern::from_connectivity(
                n,
                (0..n).map(|i| vec![i, (i + 1) % n, (i * 13 + 3) % n, (i * 7 + 11) % n]),
            )?;
            let mut matrix = CsrMatrix::zeros(pattern);
            for i in 0..n {
                for k in matrix.row_ptr()[i]..matrix.row_ptr()[i + 1] {
                    let j = matrix.columns()[k];
                    matrix.values[k] = if i == j {
                        32.
                    } else {
                        ((i * 7 + j * 3) % 9) as f64 - 4.
                    };
                }
            }
            for drop_tolerance in [0., 1e-4, 0.05, 1.] {
                for fill_limit in [1, 3, 12, 200] {
                    let opts = IlutOptions {
                        drop_tolerance,
                        fill_limit,
                    };
                    let actual = Ilut::factor(&matrix, 1e-14, &opts, &|| false)?;
                    let reference = ordered_ilut(&matrix, &opts);
                    for (a, b) in actual
                        .lower
                        .iter()
                        .chain(&actual.upper)
                        .zip(reference.lower.iter().chain(&reference.upper))
                    {
                        assert_eq!(a.len(), b.len());
                        for (&(i, x), &(j, y)) in a.iter().zip(b) {
                            assert_eq!((i, x.to_bits()), (j, y.to_bits()));
                        }
                    }
                    for (x, y) in actual.diagonal.iter().zip(&reference.diagonal) {
                        assert_eq!(x.to_bits(), y.to_bits());
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn ilut_sparse_row_preserves_fill_ties_and_reinserted_zeros() {
        let mut row = IlutRow::new(10);
        *row.entry(5, 2) = 0.;
        *row.entry(5, 2) -= 3.;
        *row.entry(5, 9) = -1.;
        *row.entry(5, 9) += 1.;
        *row.entry(5, 9) += 2.;
        assert_eq!(row.lower.len(), 1);
        assert_eq!(row.upper, vec![9]);
        assert_eq!(row.values[2], Some(-3.));
        assert_eq!(row.values[9], Some(2.));
        let mut entries = vec![(9, 1.), (7, -1.), (4, 1.), (3, -1.), (5, 1.)];
        Ilut::retain_largest(&mut entries, 2);
        assert_eq!(entries, vec![(3, -1.), (4, 1.)]);
    }

    #[test]
    fn ilut_fill_caps_both_triangles_and_drops_without_changing_matrix() -> LinearResult<()> {
        let dense = DMatrix::from_fn(30, 30, |i, j| {
            if i == j {
                40.
            } else {
                ((17 * i + 3 * j) as f64).sin()
            }
        });
        let a = from_dense(&dense)?;
        let before = a.values.clone();
        let options = IlutOptions {
            drop_tolerance: 1e-4,
            fill_limit: 3,
        };
        let ilu = Ilut::factor(&a, 1e-14, &options, &|| false)?;
        let repeat = Ilut::factor(&a, 1e-14, &options, &|| false)?;
        assert!(ilu.lower.iter().chain(&ilu.upper).all(|r| r.len() <= 3));
        assert_eq!(ilu.lower, repeat.lower);
        assert_eq!(ilu.upper, repeat.upper);
        assert_eq!(ilu.diagonal, repeat.diagonal);
        assert_eq!(a.values, before);
        assert!(matches!(
            Ilut::factor(&a, 1e-14, &options, &|| true),
            Err(LinearError::Cancelled { iterations: 0 })
        ));
        let singular = from_dense(&DMatrix::from_row_slice(2, 2, &[0., 1., 1., 0.]))?;
        assert!(matches!(
            Ilut::factor(&singular, 1e-14, &options, &|| false),
            Err(LinearError::IlutPivot { row: 0, .. })
        ));
        Ok(())
    }

    #[test]
    fn ilut_reduces_diffusion_iterations_and_respects_iteration_limit() -> LinearResult<()> {
        let side = 12;
        let n = side * side;
        let mut dense = DMatrix::identity(n, n) * 4.;
        for i in 0..n {
            for j in [
                i.checked_sub(side),
                (i + side < n).then_some(i + side),
                (i % side > 0).then(|| i - 1),
                (i % side + 1 < side).then_some(i + 1),
            ]
            .into_iter()
            .flatten()
            {
                dense[(i, j)] = -1.;
            }
        }
        let a = from_dense(&dense)?;
        let b: Vec<_> = (0..n).map(|i| ((i * 7) as f64).sin()).collect();
        let (_, base) = gmres_ilu0(&a, &b, 1e-10, &GmresOptions::default())?;
        let mut options = GmresOptions {
            ilut: Some(IlutOptions {
                drop_tolerance: 1e-4,
                fill_limit: 30,
            }),
            ..Default::default()
        };
        let (x, report) = gmres_ilu0(&a, &b, 1e-10, &options)?;
        assert!(report.iterations < base.iterations);
        assert!(a.true_residual(&x, &b)? <= 1e-10);
        options.maximum_iterations = 1;
        options.ilut.as_mut().unwrap().fill_limit = 1;
        assert!(matches!(
            gmres_ilu0(&a, &b, 1e-10, &options),
            Err(LinearError::IterationLimit { iterations: 1, .. })
        ));
        Ok(())
    }

    #[test]
    fn deferred_ilut_keeps_iterate_and_one_iteration_budget() -> LinearResult<()> {
        // This five-point stencil creates fill. At restart 2 ILU(0) still
        // needs work, but one step with all the missing fill suffices.
        let a = from_dense(&DMatrix::from_fn(25, 25, |i, j| {
            match (i / 5).abs_diff(j / 5) + (i % 5).abs_diff(j % 5) {
                0 => 4.,
                1 => -1.,
                _ => 0.,
            }
        }))?;
        let b = vec![1.; 25];
        let early = GmresOptions {
            restart: 1,
            maximum_iterations: 3,
            ..Default::default()
        };
        let mut normal = vec![];
        let result =
            gmres_ilu0_a01_residual_observed(&a, &b, 1e-12, &early, || false, &mut |i, r| {
                normal.push((i, r))
            });
        assert!(matches!(
            result,
            Err(LinearError::IterationLimit { iterations: 3, .. })
        ));
        let mut options = GmresOptions {
            ilut: Some(IlutOptions {
                drop_tolerance: 0.,
                fill_limit: 25,
            }),
            ilut_after_restarts: Some(2),
            ..early
        };
        let mut delayed = vec![];
        let (x, report) =
            gmres_ilu0_a01_residual_observed(&a, &b, 1e-12, &options, || false, &mut |i, r| {
                delayed.push((i, r))
            })?;
        assert_eq!(&normal[..5], &delayed[..5]);
        assert_eq!(delayed[4].0, 2);
        assert!(delayed[4].1 < 1. && delayed[4].1 > 1e-12);
        assert_eq!(report.method, "csr_gmres_ilu0_then_ilut");
        assert_eq!((report.iterations, report.restarts), (3, 2));
        assert_eq!(a.true_residual(&x, &b)?, report.true_relative_residual);
        assert!(report.true_relative_residual <= 1e-12);
        // Cancellation while building ILUT must include completed ILU(0) work.
        let inspected = std::cell::Cell::new(0);
        let interrupted = gmres_ilu0_a01_residual_observed(
            &a,
            &b,
            1e-12,
            &options,
            || inspected.get() >= 5,
            &mut |_, _| inspected.set(inspected.get() + 1),
        );
        assert!(matches!(
            interrupted,
            Err(LinearError::Cancelled { iterations: 2 })
        ));
        options.ilut.as_mut().unwrap().fill_limit = 1;
        assert!(matches!(
            gmres_ilu0(&a, &b, 1e-12, &options),
            Err(LinearError::IterationLimit { iterations: 3, .. })
        ));
        Ok(())
    }

    fn from_dense(a: &DMatrix<f64>) -> LinearResult<CsrMatrix> {
        let n = a.nrows();
        let connections = (0..n)
            .flat_map(|i| (0..n).filter_map(move |j| (a[(i, j)] != 0.).then_some(vec![i, j])));
        let mut matrix = CsrMatrix::zeros(CsrPattern::from_connectivity(n, connections)?);
        for i in 0..n {
            for j in 0..n {
                if a[(i, j)] != 0. {
                    matrix.add(i, j, a[(i, j)])?;
                }
            }
        }
        Ok(matrix)
    }

    #[test]
    fn condensed_interface_above_256_preserves_full_unsymmetric_operator() -> LinearResult<()> {
        let n = 400;
        assert!(CsrPattern::from_connectivity(n, [(0..n).collect()]).is_err());
        let indices = (0..n).rev().chain(0..n).collect();
        let pattern = CsrPattern::from_connectivity(n, dense_block_connectivity(indices))?;
        assert_eq!(pattern.nonzeros(), n * n);
        let mut actual = CsrMatrix::zeros(pattern);
        let dense = DMatrix::from_fn(n, n, |i, j| (3 * i + j + 1) as f64 / 8.);
        for i in 0..n {
            for j in 0..n {
                actual.add(i, j, dense[(i, j)])?;
            }
        }
        let x: Vec<_> = (0..n).map(|i| (i % 7) as f64 - 3.).collect();
        let expected = &dense * DVector::from_column_slice(&x);
        assert_eq!(actual.matvec(&x)?, expected.as_slice());
        Ok(())
    }

    #[test]
    fn condensed_symbolic_blocks_match_legacy_boundaries_without_filling_elsewhere()
    -> LinearResult<()> {
        for n in [1, 127, 128, 129, 255, 256] {
            let indices: Vec<_> = (0..n).collect();
            let a = CsrPattern::from_connectivity(n + 1, [indices.clone()])?;
            let b = CsrPattern::from_connectivity(n + 1, dense_block_connectivity(indices))?;
            assert_eq!(a.row_ptr, b.row_ptr);
            assert_eq!(a.columns, b.columns);
            assert_eq!(a.diagonal, b.diagonal);
        }
        let empty = CsrPattern::from_connectivity(3, dense_block_connectivity(vec![]))?;
        assert_eq!(empty.nonzeros(), 3);
        assert!(CsrPattern::from_connectivity(2, dense_block_connectivity(vec![2])).is_err());
        Ok(())
    }

    #[test]
    fn compiled_scatter_preserves_duplicate_order_cancellation_and_unsymmetric_values()
    -> LinearResult<()> {
        let p = CsrPattern::from_connectivity(3, [vec![0, 1], vec![1, 2]])?;
        let entries = [
            (0, 0, 1e16),
            (0, 1, 2.),
            (0, 0, 1.),
            (1, 0, -3.),
            (0, 0, -1e16),
            (2, 1, 4.),
            (1, 2, -7.),
        ];
        let plan =
            p.compile_assembly(&entries.iter().map(|&(r, c, _)| (r, c)).collect::<Vec<_>>())?;
        let mut expected = CsrMatrix::zeros(p.clone());
        let mut actual = CsrMatrix::zeros(p);
        for _ in 0..3 {
            let mut cursor = actual.assembly_cursor(&plan)?;
            for &(r, c, v) in &entries {
                expected.add(r, c, v)?;
                cursor.add(r, c, v)?;
            }
            cursor.finish()?;
        }
        assert_eq!(expected.values(), actual.values());
        assert_eq!(
            actual.matvec(&[1., 2., 3.])?,
            expected.matvec(&[1., 2., 3.])?
        );
        Ok(())
    }

    #[test]
    fn compiled_scatter_rejects_foreign_pattern_sequence_counts_and_nonfinite_values()
    -> LinearResult<()> {
        let p = CsrPattern::from_connectivity(2, [vec![0, 1]])?;
        assert!(p.compile_assembly(&[(0, 2)]).is_err());
        let diagonal = CsrPattern::from_connectivity(2, [])?;
        assert!(diagonal.compile_assembly(&[(0, 1)]).is_err());
        let plan = p.compile_assembly(&[(0, 1)])?;
        let mut foreign = CsrMatrix::zeros(CsrPattern::from_connectivity(2, [vec![0, 1]])?);
        assert!(foreign.assembly_cursor(&plan).is_err());
        let mut a = CsrMatrix::zeros(p);
        assert!(a.assembly_cursor(&plan)?.add(1, 0, 2.).is_err());
        assert!(a.assembly_cursor(&plan)?.finish().is_err());
        for value in [f64::NAN, f64::INFINITY] {
            assert!(a.assembly_cursor(&plan)?.add(0, 1, value).is_err());
        }
        let mut cursor = a.assembly_cursor(&plan)?;
        cursor.add(0, 1, 1.)?;
        assert!(cursor.add(0, 1, 2.).is_err());
        cursor.finish()?;
        a.add(0, 1, f64::MAX)?;
        assert!(a.assembly_cursor(&plan)?.add(0, 1, f64::MAX).is_err());
        assert_eq!(a.values()[1], f64::MAX);
        Ok(())
    }

    #[test]
    fn duplicate_assembly_preserves_unsymmetric_entries_and_matches_dense() -> LinearResult<()> {
        let pattern = CsrPattern::from_connectivity(3, [vec![0, 1], vec![1, 2], vec![0, 1, 1]])?;
        let mut a = CsrMatrix::zeros(pattern);
        for (i, j, v) in [
            (0, 0, 4.),
            (0, 1, 3.),
            (1, 0, -2.),
            (1, 1, 3.),
            (1, 2, 1.),
            (2, 1, -1.),
            (2, 2, 2.),
            (0, 0, 1.),
        ] {
            a.add(i, j, v)?;
        }
        assert_eq!(a.matvec(&[1., 2., 3.])?, vec![11., 7., 4.]);
        let expected = vec![1., -2., 0.5];
        let b = a.matvec(&expected)?;
        let (x, report) = gmres_ilu0(&a, &b, 1e-12, &GmresOptions::default())?;
        assert!(x.iter().zip(expected).all(|(x, y)| (x - y).abs() < 1e-12));
        assert!(report.true_relative_residual < 1e-12);
        assert!(a.add(0, 2, 1.).is_err());
        Ok(())
    }

    #[test]
    fn restarted_nonnormal_indefinite_system_matches_independent_pivoted_lu() -> LinearResult<()> {
        let n = 80;
        let mut dense = DMatrix::zeros(n, n);
        for i in 0..n {
            dense[(i, i)] = if i % 2 == 0 { 4. } else { -4. };
            if i + 1 < n {
                dense[(i, i + 1)] = 1.7;
                dense[(i + 1, i)] = -0.9;
            }
            if i + 9 < n {
                dense[(i, i + 9)] = 0.6;
                dense[(i + 9, i)] = -0.4;
            }
        }
        let a = from_dense(&dense)?;
        let b = DVector::from_fn(n, |i, _| ((i * 17) as f64).sin());
        let exact = dense
            .lu()
            .solve(&b)
            .ok_or_else(|| invalid("dense reference singular"))?;
        let options = GmresOptions {
            restart: 3,
            maximum_iterations: 500,
            ..Default::default()
        };
        let (x, report) = gmres_ilu0(&a, b.as_slice(), 1e-11, &options)?;
        assert!(report.restarts > 0);
        assert!((DVector::from_vec(x) - exact).norm() / b.norm() < 1e-10);
        assert!(report.true_relative_residual < 1e-11);
        Ok(())
    }

    #[test]
    fn row_scaling_does_not_replace_original_residual_acceptance() -> LinearResult<()> {
        let mut dense = DMatrix::zeros(60, 60);
        for i in 0..60 {
            let scale = 10f64.powi((i % 17) as i32 - 8);
            dense[(i, i)] = 5. * scale;
            for offset in [1, 7] {
                if i + offset < 60 {
                    dense[(i, i + offset)] = -scale;
                }
            }
            for offset in [1, 7] {
                if i >= offset {
                    dense[(i, i - offset)] = 0.8 * scale;
                }
            }
        }
        let a = from_dense(&dense)?;
        let expected: Vec<_> = (0..60).map(|i| (i as f64).cos()).collect();
        let b = a.matvec(&expected)?;
        let (x, report) = gmres_ilu0(&a, &b, 1e-12, &GmresOptions::default())?;
        assert!(a.true_residual(&x, &b)? < 1e-12);
        assert!(report.true_relative_residual < 1e-12);
        assert!(x.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9));
        Ok(())
    }

    #[test]
    fn invalid_pivot_limit_and_cancellation_have_distinct_failures() -> LinearResult<()> {
        assert!(CsrPattern::from_connectivity(0, []).is_err());
        assert!(CsrPattern::from_connectivity(2, [vec![2]]).is_err());
        let singular = from_dense(&DMatrix::from_row_slice(2, 2, &[1., 1., 1., 1.]))?;
        assert!(matches!(
            gmres_ilu0(&singular, &[1., 2.], 1e-10, &GmresOptions::default()),
            Err(LinearError::Pivot { .. })
        ));
        let dense = DMatrix::from_fn(20, 20, |i, j| {
            if i == j {
                4.
            } else if (i + j) % 7 == 0 {
                0.5
            } else {
                0.
            }
        });
        let a = from_dense(&dense)?;
        let b: Vec<_> = (0..20).map(|i| i as f64).collect();
        let options = GmresOptions {
            restart: 1,
            maximum_iterations: 1,
            ..Default::default()
        };
        assert!(matches!(
            gmres_ilu0(&a, &b, 1e-14, &options),
            Err(LinearError::IterationLimit { .. })
        ));
        assert!(matches!(
            gmres_ilu0_with_cancel(&a, &b, 1e-10, &options, || true),
            Err(LinearError::Cancelled { .. })
        ));
        assert!(a.matvec(&[1.]).is_err());
        let (x, r) = gmres_ilu0(&a, &[0.; 20], 1e-12, &options)?;
        assert_eq!(x, vec![0.; 20]);
        assert_eq!(r.iterations, 0);
        Ok(())
    }
    #[test]
    fn a01_residual_observation_preserves_success_and_failure() -> LinearResult<()> {
        let dense = DMatrix::from_fn(20, 20, |i, j| {
            if i == j {
                4.
            } else if (i + j) % 7 == 0 {
                0.5
            } else {
                0.
            }
        });
        let a = from_dense(&dense)?;
        let b: Vec<_> = (0..20).map(|i| i as f64).collect();
        let mut samples = Vec::new();
        let options = GmresOptions::default();
        let (plain, report) = gmres_ilu0(&a, &b, 1e-12, &options)?;
        let (observed, observed_report) =
            gmres_ilu0_a01_residual_observed(&a, &b, 1e-12, &options, || false, &mut |i, r| {
                samples.push((i, r))
            })?;
        assert_eq!(plain, observed);
        assert_eq!(report.iterations, observed_report.iterations);
        assert_eq!(
            report.true_relative_residual,
            observed_report.true_relative_residual
        );
        assert_eq!(samples.last().unwrap().1, a.true_residual(&observed, &b)?);
        let limited = GmresOptions {
            restart: 1,
            maximum_iterations: 1,
            ..options
        };
        let plain_error = gmres_ilu0(&a, &b, 1e-14, &limited).unwrap_err();
        samples.clear();
        let observed_error =
            gmres_ilu0_a01_residual_observed(&a, &b, 1e-14, &limited, || false, &mut |i, r| {
                samples.push((i, r))
            })
            .unwrap_err();
        assert_eq!(plain_error.to_string(), observed_error.to_string());
        assert!(samples.iter().any(|&(i, r)| i == 1 && r > 1e-14));
        Ok(())
    }
}
