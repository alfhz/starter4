pub const EPS: f64 = 1e-6;

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NonHomogenSolution {
    Unique(Vec<f64>),
    Infinite,
    Inconsistent,
}
#[derive(Clone, Debug, PartialEq)]
pub enum HomogenSolution {
    TrivialOnly,
    NonTrivial(Vec<f64>),
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        assert_eq!(rows.checked_mul(cols), Some(data.len()));
        Self { rows, cols, data }
    }
    pub fn get(&self, row: usize, col: usize) -> f64 {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col]
    }
    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col] = value;
    }
    pub fn multiply(&self, rhs: &Matrix) -> Option<Matrix> {
        // Kembalikan None jika kolom kiri tidak sama dengan baris kanan.
        if self.cols != rhs.rows {
            return None;
        }
        let mut data = vec![0.0; self.rows * rhs.cols];
        for r in 0..self.rows {
            for c in 0..rhs.cols {
                let mut sum = 0.0;
                for k in 0..self.cols {
                    sum += self.get(r, k) * rhs.get(k, c);
                }
                data[r * rhs.cols + c] = sum;
            }
        }
        Some(Matrix::new(self.rows, rhs.cols, data))
    }
    pub fn transpose(&self) -> Matrix {
        // Tukar posisi elemen (row, col) menjadi (col, row).
        let mut data = vec![0.0; self.rows * self.cols];
        for r in 0..self.rows {
            for c in 0..self.cols {
                data[c * self.rows + r] = self.get(r, c);
            }
        }
        Matrix::new(self.cols, self.rows, data)
    }
    pub fn det_obe(&self) -> Option<f64> {
        // Reduksi matriks persegi ke segitiga atas dengan OBE dan catat pertukaran baris.
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let mut m = self.clone();
        let mut sign = 1.0;

        for col in 0..n {
            let mut pivot_row = col;
            let mut max_val = m.get(col, col).abs();
            for row in (col + 1)..n {
                let val = m.get(row, col).abs();
                if val > max_val {
                    max_val = val;
                    pivot_row = row;
                }
            }
            if max_val <= EPS {
                return Some(0.0);
            }
            if pivot_row != col {
                for c in col..n {
                    let tmp = m.get(col, c);
                    m.set(col, c, m.get(pivot_row, c));
                    m.set(pivot_row, c, tmp);
                }
                sign = -sign;
            }
            let pivot = m.get(col, col);
            for row in (col + 1)..n {
                let factor = m.get(row, col) / pivot;
                for c in col..n {
                    let val = m.get(row, c) - factor * m.get(col, c);
                    m.set(row, c, val);
                }
            }
        }

        let mut det = sign;
        for i in 0..n {
            det *= m.get(i, i);
        }
        Some(det)
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        if self.rows != self.cols {
            return None;
        }

        let n = self.rows;
        let mut identity = Matrix::new(n, n, vec![0.0; self.data.len()]);
        for i in 0..n {
            identity.set(i, i, 1.0);
        }
        let mut augmented = self.augment(&identity);
        if augmented.rref(n).len() != n {
            return None;
        }

        for row in 0..n {
            for col in 0..n {
                identity.set(row, col, augmented.get(row, n + col));
            }
        }
        Some(identity)
    }

    pub fn rank_and_nullity(&self) -> (usize, usize) {
        let rank = self.clone().rref(self.cols).len();
        (rank, self.cols - rank)
    }

    fn augment(&self, right: &Matrix) -> Matrix {
        debug_assert_eq!(self.rows, right.rows);
        let mut data = Vec::with_capacity(self.data.len() + right.data.len());
        for row in 0..self.rows {
            let left_start = row * self.cols;
            let right_start = row * right.cols;
            data.extend_from_slice(&self.data[left_start..left_start + self.cols]);
            data.extend_from_slice(&right.data[right_start..right_start + right.cols]);
        }
        Matrix::new(self.rows, self.cols + right.cols, data)
    }

    // Kolom tambahan ikut dikenai operasi baris. Pivot hanya dicari di bagian koefisien.
    fn rref(&mut self, coefficient_cols: usize) -> Vec<usize> {
        let mut pivot_cols = Vec::new();
        for col in 0..coefficient_cols {
            let pivot_row = pivot_cols.len();
            let Some(best_row) = (pivot_row..self.rows).max_by(|&left, &right| {
                self.get(left, col)
                    .abs()
                    .total_cmp(&self.get(right, col).abs())
            }) else {
                break;
            };
            let pivot = self.get(best_row, col);
            if pivot.abs() <= EPS {
                for row in pivot_row..self.rows {
                    self.set(row, col, 0.0);
                }
                continue;
            }

            if best_row != pivot_row {
                for c in 0..self.cols {
                    self.data
                        .swap(pivot_row * self.cols + c, best_row * self.cols + c);
                }
            }
            for c in col + 1..self.cols {
                self.set(pivot_row, c, self.get(pivot_row, c) / pivot);
            }
            self.set(pivot_row, col, 1.0);

            for row in 0..self.rows {
                if row == pivot_row {
                    continue;
                }
                let factor = self.get(row, col);
                if factor == 0.0 {
                    continue;
                }
                for c in col + 1..self.cols {
                    self.set(row, c, self.get(row, c) - factor * self.get(pivot_row, c));
                }
                self.set(row, col, 0.0);
            }
            pivot_cols.push(col);
        }
        pivot_cols
    }
}

pub fn solve_spl_non_homogen(a: &Matrix, b: &[f64]) -> NonHomogenSolution {
    if b.len() != a.rows {
        return NonHomogenSolution::Inconsistent;
    }

    let mut augmented = a.augment(&Matrix::new(a.rows, 1, b.to_vec()));
    let rank = augmented.rref(a.cols).len();
    // Baris di bawah pivot memiliki koefisien nol. Ruas kanan nonnol berarti 0 = b.
    if (rank..a.rows).any(|row| augmented.get(row, a.cols).abs() > EPS) {
        return NonHomogenSolution::Inconsistent;
    }
    if rank < a.cols {
        return NonHomogenSolution::Infinite;
    }

    NonHomogenSolution::Unique((0..a.cols).map(|row| augmented.get(row, a.cols)).collect())
}

pub fn solve_spl_homogen(a: &Matrix) -> HomogenSolution {
    let mut reduced = a.clone();
    let pivot_cols = reduced.rref(a.cols);
    let free_col = pivot_cols
        .iter()
        .enumerate()
        .find_map(|(col, &pivot)| (col != pivot).then_some(col))
        .unwrap_or(pivot_cols.len());
    if free_col == a.cols {
        return HomogenSolution::TrivialOnly;
    }

    // Satu variabel bebas bernilai 1, variabel bebas lainnya tetap 0.
    let mut solution = vec![0.0; a.cols];
    solution[free_col] = 1.0;
    for (row, pivot_col) in pivot_cols.into_iter().enumerate() {
        solution[pivot_col] = -reduced.get(row, free_col);
    }
    HomogenSolution::NonTrivial(solution)
}

pub fn cross_product_3d(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    // Hitung hasil kali silang 3D sesuai kaidah tangan kanan.
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
