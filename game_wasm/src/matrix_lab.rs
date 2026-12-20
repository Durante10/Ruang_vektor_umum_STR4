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
        todo!("Tukarkan baris dengan kolom.")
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
        todo!("Tentukan rank dan dimensi kernel.")
    }
}

pub fn solve_spl_non_homogen(_a: &Matrix, _b: &[f64]) -> NonHomogenSolution {
    todo!("Bedakan solusi unik, tak hingga, dan sistem tidak konsisten.")
}
pub fn solve_spl_homogen(_a: &Matrix) -> HomogenSolution {
    todo!("Jika ada variabel bebas, kembalikan satu vektor kernel bukan nol.")
}
pub fn cross_product_3d(_a: [f64; 3], _b: [f64; 3]) -> [f64; 3] {
    todo!("Hitung hasil kali silang dengan kaidah tangan kanan.")
}

#[cfg(test)]
mod tests;
