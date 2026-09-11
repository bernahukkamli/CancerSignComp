# CancerSignComp — Durum Notu

**Tarih:** 11 Eylül 2026
**Makale:** CancerSignComp_SoftwareX_v13.docx
**Durum:** Gönderime hazır. Analiz, metin, şekil, ek tablolar ve arşiv tamam.

**Arşiv:** GitHub v0.2.1 (commit 7c572db)
Version DOI: 10.5281/zenodo.22709442 · Concept DOI: 10.5281/zenodo.22681928

---

## 1. Kapsam

3 kanser, 9 imza, kanser başına 2 kohort (1 TCGA + 1 GEO).

| Kanser | Keşif | n | Dış kohort | n | İmza |
|---|---|---|---|---|---|
| COAD | TCGA-COAD | 350 | GSE17536 | 177 | Chen_2019, Liang_2021, Fang_2021 |
| PAAD | TCGA-PAAD | 174 | GSE62452 | 64 | Wu_2019, Raman_2018, Du_2023, Deng_2022 |
| LUAD | TCGA-LUAD | 384 | GSE72094 | 393 | AlDherasi_2021, Xie_2019 |

Evre dağılımları (I/II/III/IV):
TCGA-COAD 350 (evresiz 86 çıkarıldı) · GSE17536 177
TCGA-PAAD 21/146/3/4 · GSE62452 4/44/10/6
TCGA-LUAD 215/89/59/21 · GSE72094 254/67/57/15

---

## 2. Diskteki kod

**Kural: imza tanımı veya koşum kodu konsolda kalmayacak.**
`kaydet()` panodaki bloğu dosyaya yazar, 10 satırdan azsa dosyaya dokunmaz.

```r
source("dev/kaydet.R")
source("dev/load_tcga_coad.R"); source("dev/load_GSE17536.R"); source("dev/run_coad.R")
source("dev/load_tcga_paad.R"); source("dev/load_GSE62452.R"); source("dev/run_paad.R")
source("dev/load_tcga_luad.R"); source("dev/load_GSE72094.R"); source("dev/run_luad.R")
source("dev/fig1b.R"); source("dev/supplementary.R")
```

Bu dizi 11 Eylül'de sıfır bellekle baştan koşuldu, hatasız.

`dev/` içindekiler: dokuz veri/koşum dosyası, `fig1b.R`, `supplementary.R`,
`tara_luad_geo.R` (dış kohort seçimini belgeler), `arsivle.R`, `kaydet.R`.
Eski betikler ve çıktılar `dev/archive/` altına taşındı (40 dosya, silinmedi).

---

## 3. Yöntem kuralları (üç kanserde de aynı)

1. **Kapsama ≥ %80** — altında kalan imza-kohort çifti raporlanmaz.
   Eksik genler: WDR78 (Fang, iki COAD kohortu, 11/12), ARNTL2 (Wu, GSE62452, 8/9),
   CAVIN2 (AlDherasi, GSE72094, 6/7). Üçü de eşiği geçiyor.
2. **Tekrarlayan hasta** — TCGA barkodunun ilk 12 hanesi; ilki tutulur.
   COAD'da 21, LUAD'da 15 örnek çıktı; PAAD'da tekrar yok.
3. **Medyan kesim noktası** — tüm imzalarda.
4. **Ortak log2 ölçeği** — TCGA matrisleri log2(TPM+1); GEO kohortları zaten log2.

---

## 4. Sonuçlar (v10 dosyaları, log2 sonrası)

### COAD — TNM: 0.7204 (TCGA, p<0.0001) / 0.7444 (GSE17536)
| İmza | Kohort | C | ΔC | p |
|---|---|---|---|---|
| Chen_2019 | TCGA | 0.7136 | −0.0068 | <0.0001 |
| Chen_2019 | GSE17536 | 0.5859 | −0.1585 | 0.0572 |
| Liang_2021 | TCGA | 0.6310 | −0.0894 | 0.0001 |
| Liang_2021 | GSE17536 | 0.5230 | −0.2214 | 0.4504 |
| Fang_2021 | TCGA | 0.7119 | −0.0085 | <0.0001 |
| Fang_2021 | GSE17536 | 0.5657 | −0.1787 | 0.1801 |

### PAAD — TNM: 0.5096 (TCGA, p=0.7023) / 0.5049 (GSE62452)
| İmza | Kohort | C | ΔC | p |
|---|---|---|---|---|
| Wu_2019 | TCGA | 0.6797 | +0.1701 | <0.0001 |
| Wu_2019 | GSE62452 | 0.5582 | +0.0533 | 0.0840 |
| Raman_2018 | TCGA | 0.6441 | +0.1345 | 0.0163 |
| Raman_2018 | GSE62452 | 0.6037 | +0.0988 | 0.0031 |
| Du_2023 | TCGA | 0.7212 | +0.2116 | <0.0001 |
| Du_2023 | GSE62452 | 0.5323 | +0.0274 | 0.8438 |
| Deng_2022 | TCGA | 0.6472 | +0.1376 | <0.0001 |
| Deng_2022 | GSE62452 | 0.5403 | +0.0354 | 0.6604 |

### LUAD — TNM: 0.6679 (TCGA, p<0.0001) / 0.6343 (GSE72094)
| İmza | Kohort | C | ΔC | p |
|---|---|---|---|---|
| AlDherasi_2021 | TCGA | 0.5852 | −0.0827 | 0.0622 |
| AlDherasi_2021 | GSE72094 | 0.6014 | −0.0329 | 0.0552 |
| Xie_2019 | TCGA | 0.6194 | −0.0485 | 0.0018 |
| Xie_2019 | GSE72094 | 0.6510 | **+0.0167** | 0.0005 |

---

## 5. Makalenin tezi

ΔC ancak karşılaştırma ölçütü kendi başına bilgi veriyorsa yorumlanabilir.

- **Geçerli zemin (COAD, LUAD):** TNM 0.63–0.74. Beş imza, dört kohort.
  ΔC aralığı −0.221 ile **+0.017** arası. Tek pozitif değer Xie/GSE72094,
  ve aynı imza keşif kohortunda −0.049.
- **Çökmüş zemin (PAAD):** TNM 0.51 (p=0.70), çünkü hastaların %96'sı evre I–II.
  Dört imzanın dördü de pozitif ΔC, en yükseği **+0.212**.

Merkezî sayı: geçerli karşılaştırmada tavan +0.017, geçersizde +0.212.

Bağımsız destek: Du (Şekil 5a–c) evre AUC 0.480/0.475/0.490; Deng (Şekil 4E) 0.475;
Al-Dherasi çok değişkenli evre HR 1.326, p=0.192. Üç makale, kendi verilerinde aynı sonuç.

---

## 6. Künyeler (hepsi PDF ile doğrulandı)

- Chen L, Lu D, Sun K, Xu Y, Hu P, Li X, Xu F. *Gene* 2019;692:119–125. doi:10.1016/j.gene.2019.01.001
- Liang Y, Wu X, Su Q, Liu Y, Xiao H. *J Inflamm Res* 2021;14:3809–3821. doi:10.2147/JIR.S321852
- Fang Z, Xu S, Xie Y, Yan W. *World J Surg Oncol* 2021;19:13. doi:10.1186/s12957-020-02116-y
- Al-Dherasi A, et al. *Cancer Cell Int* 2021;21:294. doi:10.1186/s12935-021-01975-z
- Xie H, Xie C. *Biomed Res Int* 2019;2019:4250613.
- Diao X, Guo C, Li S. *Thorac Cancer* 2023;14(3):320–330. (dışlandı)

**Uyarı:** eski DURUM.md'de Chen_2019 için verilen PubMed sorgusu
(`TIMP1 AND SLC4A4 AND NMUR1 AND TACR3`) yanlıştı — o dört gen **Liang**'a ait.

### Dışlananlar
- Puleo_2018, Moffitt_2015, Winter_2012 — hasta düzeyinde skorlama kuralı yok (alt tip sınıflandırıcısı)
- Diao_2023 — katsayılar kendi HR değerleriyle tutarsız (ITGA8 +0.0577 / HR 0.884)
- Zhao2020, FattyAcid_LUAD, Lin2021 — kaynak yayın ve skorlama kuralı doğrulanamadı

---

## 7. Çıktılar

- `CancerSignComp_SoftwareX_v13.docx` — makale
- `fig1b.png` / `fig1b.pdf` — Şekil 1B
- `CancerSignComp_Supplementary.xlsx` — 6 sayfa (3 sonuç + 3 kapsama tablosu)
- `results_{coad,paad,luad}_v10.RData`, `kapsama_{coad,paad,luad}.RData`

Gönderim paketi: `CancerSignComp_SoftwareX_v13.docx` + `fig1b.pdf` + `CancerSignComp_Supplementary.xlsx`

---

## 8. Açık işler

Gönderimi engelleyen bir iş kalmadı.

1. **Xie'nin +0.0167'si için güven aralığı.** Sıfırı içeriyorsa metinde
   "istatistiksel olarak ayırt edilemez" denebilir. `compare_to_staging()` CI döndürüyor.
   İsteğe bağlı; metni sağlamlaştırır.
2. **İkinci paket kopyası:** `C:/Users/berna/CancerSignComp`. Proje klasöründen ayrı;
   ne olduğu netleşmeli, eski sürümse sessizce yanlış fonksiyon yükleyebilir.
3. **`kaydet.R` ve `arsivle.R`** depoda duruyor (çalışma araçları). Zararsız, istenirse çıkarılır.

### Tamamlananlar (11 Eyl)
- GitHub push + v0.2.0 ve v0.2.1 release'leri, Zenodo arşivi
- Depo temizliği: kök klasör ve `dev/` sadeleşti; kökte yalnızca paket dosyaları
  ve gönderim çıktıları kaldı, `inst/extdata` takipten çıkarıldı
- Kaynakça: Chen ve Liang künyeleri PDF ile doğrulandı, metinde doğrulanmamış künye kalmadı
- Şekil 1B yeniden çizildi (kohort başına TNM noktası)
- Ek tablolar üretildi (6 sayfa)

---

## 9. Bu turda yakalanan hatalar

Kod dosyaya taşındıkça üçü de görünür oldu:

1. LUAD hattı hiç kayıtlı değildi — yeniden kuruldu, dış kohort GSE68465'ten
   GSE72094'e taşındı (GSE68465'te kapsama %57 ve %33).
2. TCGA-COAD'da 21 tekrarlayan hasta örneği vardı (n 371 → 350).
3. TCGA-COAD ve TCGA-PAAD matrisleri ham TPM'di, GEO kohortları log2.
   Düzeltme sonrası COAD ve PAAD'ın bütün C-index'leri değişti.
