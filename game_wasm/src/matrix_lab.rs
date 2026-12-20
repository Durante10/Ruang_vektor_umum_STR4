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
        if self.cols != rhs.rows {
            return None;
        }

        let mut data = vec![0.0; self.rows * rhs.cols];

        for i in 0..self.rows {
            for j in 0..rhs.cols {
                let mut sum = 0.0;
                for k in 0..self.cols {
                    sum += self.get(i, k) * rhs.get(k, j);
                }
                data[i * rhs.cols + j] = sum;
            }
        }

        Some(Matrix::new(self.rows, rhs.cols, data))
    }
    pub fn transpose(&self) -> Matrix {
        // Hasil transpos berukuran cols x rows.
        let mut data = vec![0.0; self.rows * self.cols];
        for i in 0..self.rows {
            for j in 0..self.cols {
                // Entri baris i kolom j pindah ke baris j kolom i.
                data[j * self.rows + i] = self.get(i, j);
            }
        }
        Matrix::new(self.cols, self.rows, data)
    }
    pub fn det_obe(&self) -> Option<f64> {
        // 1. Determinan hanya ada untuk matriks persegi
        if self.rows != self.cols {
            return None;
        }

        let n = self.rows;
        // Kasus matriks kosong 0x0 secara konvensi bernilai 1.0
        if n == 0 {
            return Some(1.0);
        }

        let mut mat = self.clone();
        let mut det = 1.0;

        for k in 0..n {
            // 2. Pivoting parsial: cari baris p dengan nilai mutlak terbesar di kolom k
            let mut p = k;
            let mut max_val = mat.get(k, k).abs();
            for i in (k + 1)..n {
                let val = mat.get(i, k).abs();
                if val > max_val {
                    max_val = val;
                    p = i;
                }
            }

            // 3. Jika pivot ~ 0, matriks singular -> determinan = 0.0
            if max_val < EPS {
                return Some(0.0);
            }

            // 4. Tukar baris jika p != k dan balik tanda determinan
            if p != k {
                for col in k..n {
                    let temp = mat.get(k, col);
                    mat.set(k, col, mat.get(p, col));
                    mat.set(p, col, temp);
                }
                det = -det;
            }

            let pivot = mat.get(k, k);
            det *= pivot;

            // 5. OBE: nol-kan semua elemen di bawah pivot
            for i in (k + 1)..n {
                let faktor = mat.get(i, k) / pivot;
                for col in k..n {
                    let baru = mat.get(i, col) - faktor * mat.get(k, col);
                    mat.set(i, col, baru);
                }
            }
        }

        Some(det)
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        // 1. Invers hanya ada untuk matriks persegi
        if self.rows != self.cols {
            return None;
        }

        let n = self.rows;
        if n == 0 {
            return Some(Matrix::new(0, 0, vec![]));
        }

        // 2. Bangun matriks augmented [A | I] berukuran n x 2n
        let mut aug = Matrix::new(n, 2 * n, vec![0.0; n * 2 * n]);
        for i in 0..n {
            for j in 0..n {
                aug.set(i, j, self.get(i, j));
            }
            aug.set(i, n + i, 1.0); // Bagian kanan adalah matriks identitas I
        }

        // 3. Proses eliminasi Gauss-Jordan per kolom
        for k in 0..n {
            // Pivoting parsial: cari nilai mutlak terbesar di kolom k (mulai baris k)
            let mut p = k;
            let mut max_val = aug.get(k, k).abs();
            for i in (k + 1)..n {
                let val = aug.get(i, k).abs();
                if val > max_val {
                    max_val = val;
                    p = i;
                }
            }

            // Jika pivot mendekati nol, matriks singular (tidak punya invers)
            if max_val < EPS {
                return None;
            }

            // Tukar baris k dengan baris p jika berbeda
            if p != k {
                for col in k..(2 * n) {
                    let temp = aug.get(k, col);
                    aug.set(k, col, aug.get(p, col));
                    aug.set(p, col, temp);
                }
            }

            // Normalisasi baris k agar elemen pivot aug(k, k) menjadi 1.0
            let pivot = aug.get(k, k);
            for col in k..(2 * n) {
                let baru = aug.get(k, col) / pivot;
                aug.set(k, col, baru);
            }

            // Eliminasi semua baris lain (di atas maupun di bawah pivot)
            for i in 0..n {
                if i == k {
                    continue;
                }
                let faktor = aug.get(i, k);
                for col in k..(2 * n) {
                    let baru = aug.get(i, col) - faktor * aug.get(k, col);
                    aug.set(i, col, baru);
                }
            }
        }

        // 4. Ekstrak bagian kanan [A^-1] dari matriks augmented
        let mut inv_data = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                inv_data[i * n + j] = aug.get(i, n + j);
            }
        }

        Some(Matrix::new(n, n, inv_data))
    }
    pub fn rank_and_nullity(&self) -> (usize, usize) {
        // Rank = banyak kolom pivot. Nulitas = banyak kolom bebas.
        let (_, pivots) = self.rref();
        let rank = pivots.len();
        (rank, self.cols - rank)
    }

    /// Bentuk eselon baris tereduksi (RREF) dengan pivoting parsial,
    /// beserta daftar kolom pivot. Dipakai rank_and_nullity dan solve_spl_homogen.
    fn rref(&self) -> (Matrix, Vec<usize>) {
        let mut m = self.clone();
        let mut pivots = Vec::new();
        let mut row = 0;
        for col in 0..self.cols {
            if row == self.rows {
                break;
            }
            // Cari baris dengan nilai mutlak terbesar di kolom ini.
            let mut p = row;
            for i in (row + 1)..self.rows {
                if m.get(i, col).abs() > m.get(p, col).abs() {
                    p = i;
                }
            }
            // Kolom ini tidak punya pivot, jadi variabelnya bebas.
            if m.get(p, col).abs() < EPS {
                continue;
            }
            if p != row {
                for c in 0..self.cols {
                    let temp = m.get(row, c);
                    m.set(row, c, m.get(p, c));
                    m.set(p, c, temp);
                }
            }
            // Jadikan pivot bernilai 1.
            let pivot = m.get(row, col);
            for c in 0..self.cols {
                m.set(row, c, m.get(row, c) / pivot);
            }
            // Nolkan kolom pivot di semua baris lain.
            for i in 0..self.rows {
                if i == row {
                    continue;
                }
                let factor = m.get(i, col);
                for c in 0..self.cols {
                    m.set(i, c, m.get(i, c) - factor * m.get(row, c));
                }
            }
            pivots.push(col);
            row += 1;
        }
        (m, pivots)
    }
}

pub fn solve_spl_non_homogen(a: &Matrix, b: &[f64]) -> NonHomogenSolution {
    let m = a.rows;
    let n = a.cols;
    assert_eq!(b.len(), m, "Panjang vektor b harus sama dengan jumlah baris matriks A");

    // 1. Bangun matriks augmented [A | b] berukuran m x (n + 1)
    let mut aug = Matrix::new(m, n + 1, vec![0.0; m * (n + 1)]);
    for i in 0..m {
        for j in 0..n {
            aug.set(i, j, a.get(i, j));
        }
        aug.set(i, n, b[i]);
    }

    // 2. Eliminasi Gauss-Jordan (menuju RREF) dengan pivoting parsial
    let mut pivot_row = 0;

    for col in 0..n {
        if pivot_row == m {
            break;
        }

        // Cari baris p dengan nilai mutlak terbesar di kolom `col`
        let mut p = pivot_row;
        let mut max_val = aug.get(p, col).abs();
        for i in (pivot_row + 1)..m {
            let val = aug.get(i, col).abs();
            if val > max_val {
                max_val = val;
                p = i;
            }
        }

        // Jika seluruh kolom di bawah ~ 0, lewati (bukan kolom pivot / variabel bebas)
        if max_val < EPS {
            continue;
        }

        // Tukar baris pivot_row dengan baris p
        if p != pivot_row {
            for c in col..=n {
                let temp = aug.get(pivot_row, c);
                aug.set(pivot_row, c, aug.get(p, c));
                aug.set(p, c, temp);
            }
        }

        // Normalisasi baris pivot agar elemen pivot bernilai 1.0
        let pivot = aug.get(pivot_row, col);
        for c in col..=n {
            let baru = aug.get(pivot_row, c) / pivot;
            aug.set(pivot_row, c, baru);
        }

        // Eliminasi semua baris lain (di atas maupun di bawah pivot)
        for i in 0..m {
            if i == pivot_row {
                continue;
            }
            let faktor = aug.get(i, col);
            for c in col..=n {
                let baru = aug.get(i, c) - faktor * aug.get(pivot_row, c);
                aug.set(i, c, baru);
            }
        }

        pivot_row += 1;
    }

    // 3. Cek inkonsistensi: baris di bawah pivot_row seluruh koefisien A-nya sudah 0
    for i in pivot_row..m {
        if aug.get(i, n).abs() > EPS {
            return NonHomogenSolution::Inconsistent;
        }
    }

    // 4. Jika jumlah pivot (rank) < jumlah variabel (n), solusi tak hingga
    if pivot_row < n {
        return NonHomogenSolution::Infinite;
    }

    // 5. Solusi unik: langsung baca dari kolom paling kanan (RHS)
    let mut x = vec![0.0; n];
    for i in 0..n {
        x[i] = aug.get(i, n);
    }

    NonHomogenSolution::Unique(x)
}
pub fn solve_spl_homogen(a: &Matrix) -> HomogenSolution {
    let (r, pivots) = a.rref();
    // Tanpa kolom bebas (rank = banyak kolom), solusinya hanya x = 0.
    let Some(free) = (0..a.cols).find(|c| !pivots.contains(c)) else {
        return HomogenSolution::TrivialOnly;
    };
    // Pilih variabel bebas pertama = 1, variabel bebas lain = 0.
    // Baris pivot ke-i di RREF berbunyi x_pivot + r[i][free] * x_free = 0.
    let mut v = vec![0.0; a.cols];
    v[free] = 1.0;
    for (i, &p) in pivots.iter().enumerate() {
        v[p] = -r.get(i, free);
    }
    HomogenSolution::NonTrivial(v)
}
pub fn cross_product_3d(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    // Determinan [[i, j, k], [a1, a2, a3], [b1, b2, b3]] dengan ekspansi baris pertama.
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
