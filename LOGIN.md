# Akun Uji Sprint 04

Akun ini dipakai untuk pengujian ruangan B1-B4 pada jobsheet Sprint 04.

| Data | Isi |
| --- | --- |
| Nama pengguna | `251524092` |
| Kata sandi | `Cobainle` |
| Alamat game | http://localhost:43106/ |
| Basis data | `server/game.db` |
| Progres tersimpan | B1-B4 terverifikasi (label `4/4 panel`) |

## Cara login

1. Dari folder utama repo, jalankan:

   ```sh
   cd game_wasm
   wasm-pack build --target web --out-dir ../public/pkg
   cd ../server
   cargo run --locked
   ```

2. Tunggu sampai terminal menampilkan `Server berjalan di http://localhost:43106`.
3. Buka http://localhost:43106/, isi nama pengguna dan kata sandi di atas, lalu pilih **Login**.

## Catatan

Akun dan progresnya tersimpan di `server/game.db` milik penguji. File ini tidak ikut di repo karena tercantum di `.gitignore`, sehingga dikirim terpisah bersama pengumpulan di Microsoft Teams. Kalau server dijalankan dengan `game.db` baru, login pertama dengan nama pengguna ini akan membuat akun baru tanpa progres.
