# B. Sabitler, frekanslar ve büyüklük mertebeleri

Bu ek, gerektiğinde açıp bakmak içindir. Değerler, pygnsslab'ın kullandığı değerlerdir. Türetilen bütün sayılar bir yerden kopyalanmamış, bu değerlerden hesaplanmıştır. Bunları kendiniz nasıl hesaplayacağınızı son kısım gösterir.

İçindekiler: [B.1 fiziksel sabitler](#b1-fiziksel-sabitler), [B.2 sistemlerin sabitleri](#b2-uydu-sistemlerinin-sabitleri), [B.3 elipsoitler](#b3-elipsoitler), [B.4 zaman](#b4-zaman), [B.5 frekanslar](#b5-taşıyıcı-frekanslar-ve-dalga-boyları), [B.6 GLONASS kanalları](#b6-glonass-kanalları), [B.7 kombinasyonlar](#b7-i̇ki-frekansın-kombinasyonları),
[B.8 hataların büyüklükleri](#b8-hatalar-ne-kadar-büyüktür), [B.9 dönüşümler](#b9-dönüşümler), [B.10 doğruluklar](#b10-ne-kadar-doğruluk-beklenir), [B.11 tabloların hesaplanması](#b11-tabloların-hesaplanması).

## B.1 Fiziksel sabitler

| ad | sembol | değer | birim |
|---|---|---:|---|
| boşlukta ışık hızı (kesin) | $c$ | 299 792 458 | m/s |
| evrensel çekim sabiti çarpı Dünya'nın kütlesi ([Petit ve Luzum, 2010][petit-luzum-2010], 1. bölüm) | $GM$ | $3.986004418\times10^{14}$ | m³/s² |
| aynısı, Güneş | $GM_\odot$ | $1.32712440018\times10^{20}$ | m³/s² |
| aynısı, Ay | $GM_M$ | $4.902800066\times10^{12}$ | m³/s² |
| Dünya'nın dönme hızı | $\omega_E$ | $7.2921151467\times10^{-5}$ | rad/s |
| astronomik birim (kesin) | AU | 149 597 870 700 | m |
| görelilik saat teriminin sabiti ([IS-GPS-200][is-gps-200]), GPS'in $GM$ değeriyle (B.2) $-2\sqrt{GM}/c^2$ | $F$ | $-4.442807633\times10^{-10}$ | s/√m |
| TEC birimi | TECU | $10^{16}$ | elektron/m² |
| iyonosfer gecikmesinin sabiti | $K$ | 40.3082 | m³/s² |
| Dünya'nın ortalama yarıçapı, ince iyonosfer tabakası için | $R$ | 6 371 000 | m |

Işık hızı ve astronomik birim tanım gereği kesindir. Dünya'nın, Güneş'in ve Ay'ın $GM$ değerleri yörüngeler ve gelgitler için gereklidir; bunlar için Güneş ve Ay değerlerinin son basamakları önemli değildir ([7.](07-orbits.md) ve [12.](12-tides.md) bölümler). $K$ sabiti, [10. bölümdeki](10-ionosphere.md) $I=K\cdot\mathrm{TEC}/f^2$ formülüne aittir.

## B.2 Uydu sistemlerinin sabitleri

Bir uydunun yayın yörüngesi, daha iyi değerler bilinse bile, kendi arayüz belgesindeki sabitlerle hesaplanmalıdır ([IS-GPS-200][is-gps-200]; [IS-QZSS-PNT][is-qzss-pnt]; [NavIC ICD][navic-icd]; [Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]; [GLONASS ICD][glonass-icd]). Yörünge parametreleri bu sabitlerle belirlenmiştir. Onları değiştiren, yörüngeyi de değiştirir.

| sistem | $GM$ [m³/s²] | $\omega_E$ [rad/s] |
|---|---:|---:|
| GPS, QZSS, NavIC, SBAS | $3.986005\times10^{14}$ | $7.2921151467\times10^{-5}$ |
| Galileo | $3.986004418\times10^{14}$ | $7.2921151467\times10^{-5}$ |
| BeiDou | $3.986004418\times10^{14}$ | $7.292115\times10^{-5}$ |
| GLONASS | $3.9860044\times10^{14}$ | $7.292115\times10^{-5}$ |

Bunun etkisi ne kadardır? GPS ve Galileo'nun iki $GM$ değeri, değerin $1.5\times10^{-7}$ katı kadar farklıdır. Kepler'in üçüncü yasasına göre, verilen bir büyük yarı eksende ortalama hareket bunun yarısı kadar değişir; uydu da bir saat sonra yörüngesi boyunca 1 m kaymış olurdu.

GLONASS yörüngelerinin integrasyonu için ayrıca Dünya'nın PZ-90 sistemindeki şekli gerekir ([GLONASS ICD][glonass-icd]): $a$ = 6 378 136 m ve $J_2=1.0826257\times10^{-3}$.

## B.3 Elipsoitler

| elipsoit | büyük yarı eksen $a$ [m] | $1/f$ | küçük yarı eksen $b$ [m] | $e^2$ |
|---|---:|---:|---:|---:|
| WGS 84 | 6 378 137 | 298.257223563 | 6 356 752.3142 | 0.006694379990 |
| GRS 80 | 6 378 137 | 298.257222101 | 6 356 752.3141 | 0.006694380023 |

İki elipsoidin, yani WGS 84 ile GRS 80'inkinin ([Moritz, 2000][moritz-2000]), büyük yarı ekseni aynıdır ([EPSG Geodetic Parameter Dataset][epsg]). Küçük yarı eksenleri 0.1 mm farklıdır, yani uygulamada ikisi aynıdır. Elipsoidal ve kartezyen koordinatlar arasındaki formüller için bkz. [3. bölüm](03-coordinates.md).

## B.4 Zaman

| büyüklük | değer |
|---|---|
| bir gün, bir hafta | 86 400 s, 604 800 s |
| Jülyen yılı | 365.25 gün |
| GPS zamanının başlangıcı | 6 Ocak 1980, 00:00 UTC ([IS-GPS-200][is-gps-200]) |
| Galileo hafta sayımının başlangıcı | 22 Ağustos 1999, 00:00 GPS zamanı ([Galileo OS SIS ICD][galileo-icd]) |
| BeiDou zamanının başlangıcı | 1 Ocak 2006, 00:00 UTC ([BeiDou ICD][beidou-icd]) |
| TAI eksi GPS zamanı | 19 s |
| GPS zamanı eksi BeiDou zamanı | 14 s |
| GPS zamanı eksi UTC, 1 Ocak 2017'den beri | 18 s |
| GLONASS zamanı | UTC artı 3 saat ([GLONASS ICD][glonass-icd]) |
| GPS zamanının başlangıcının Modified Julian Date (MJD) değeri | 44 244 |

Bkz. [2. bölüm](02-time.md).

## B.5 Taşıyıcı frekanslar ve dalga boyları

Parantez içindeki *bant rakamı* (band digit), ölçü dosyalarının kullandığı rakamdır ([Gini ve Hauschild, 2024][gini-hauschild-2024]). $\mu=(f_{L1}/f)^2$, iyonosfer gecikmesinin L1'e göre büyüklüğüdür. Son iki sütun, 1 TECU için iyonosfer gecikmesini milimetre ve taşıyıcının çevrimi cinsinden verir.

| sinyaller (bant rakamı) | $f$ [MHz] | $f$ / 10.23 MHz | $\lambda$ [mm] | L1'e göre $\mu$ | TECU başına gecikme [mm] | [çevrim] |
|---|---:|---:|---:|---:|---:|---:|
| NavIC S (9) | 2 492.028 | 243.6 | 120.301 | 0.3997 | 64.9 | 0.540 |
| GLONASS G1a (4) | 1 600.995 | 156.5 | 187.254 | 0.9683 | 157.3 | 0.840 |
| GPS L1 (1), QZSS L1 (1), Galileo E1 (1), BeiDou B1C (1), NavIC L1 (1), SBAS L1 (1) | 1 575.420 | 154.0 | 190.294 | 1.0000 | 162.4 | 0.853 |
| BeiDou B1I (2) | 1 561.098 | 152.6 | 192.039 | 1.0184 | 165.4 | 0.861 |
| QZSS L6 (6), Galileo E6 (6) | 1 278.750 | 125.0 | 234.442 | 1.5178 | 246.5 | 1.051 |
| BeiDou B3I (6) | 1 268.520 | 124.0 | 236.332 | 1.5424 | 250.5 | 1.060 |
| GLONASS G2a (6) | 1 248.060 | 122.0 | 240.207 | 1.5934 | 258.8 | 1.077 |
| GPS L2 (2), QZSS L2 (2) | 1 227.600 | 120.0 | 244.210 | 1.6469 | 267.5 | 1.095 |
| Galileo E5b (7), BeiDou B2I, B2b (7) | 1 207.140 | 118.0 | 248.349 | 1.7032 | 276.6 | 1.114 |
| GLONASS G3 (3) | 1 202.025 | 117.5 | 249.406 | 1.7178 | 279.0 | 1.119 |
| Galileo E5 (8), BeiDou B2 (8) | 1 191.795 | 116.5 | 251.547 | 1.7474 | 283.8 | 1.128 |
| GPS L5 (5), QZSS L5 (5), Galileo E5a (5), BeiDou B2a (5), NavIC L5 (5), SBAS L5 (5) | 1 176.450 | 115.0 | 254.828 | 1.7933 | 291.2 | 1.143 |

Bütün frekanslar 10.23 MHz'in onda birinin katlarıdır. GLONASS G1 ve G2 uyduya bağlıdır ve sonraki kısımda verilir ([GLONASS ICD][glonass-icd]).

Akılda tutmaya değer: **1 TECU, L1'i 16 cm geciktirir**, bir dalga boyundan az. En yüksek frekansın gecikmesi en küçüktür.

## B.6 GLONASS kanalları

$f_1=1602\ \mathrm{MHz}+k\cdot562.5\ \mathrm{kHz}$ ve $f_2=1246\ \mathrm{MHz}+k\cdot437.5\ \mathrm{kHz}$ ([20. bölüm](20-glonass.md)):

| $k$ | G1 [MHz] | $\lambda_1$ [mm] | G2 [MHz] | $\lambda_2$ [mm] | wide-lane [m] | narrow-lane [mm] |
|---:|---:|---:|---:|---:|---:|---:|
| −7 | 1598.0625 | 187.597 | 1242.9375 | 241.197 | 0.8442 | 105.524 |
| −6 | 1598.6250 | 187.531 | 1243.3750 | 241.112 | 0.8439 | 105.486 |
| −5 | 1599.1875 | 187.465 | 1243.8125 | 241.027 | 0.8436 | 105.449 |
| −4 | 1599.7500 | 187.400 | 1244.2500 | 240.942 | 0.8433 | 105.412 |
| −3 | 1600.3125 | 187.334 | 1244.6875 | 240.858 | 0.8430 | 105.375 |
| −2 | 1600.8750 | 187.268 | 1245.1250 | 240.773 | 0.8427 | 105.338 |
| −1 | 1601.4375 | 187.202 | 1245.5625 | 240.688 | 0.8424 | 105.301 |
| 0 | 1602.0000 | 187.136 | 1246.0000 | 240.604 | 0.8421 | 105.264 |
| +1 | 1602.5625 | 187.071 | 1246.4375 | 240.519 | 0.8418 | 105.227 |
| +2 | 1603.1250 | 187.005 | 1246.8750 | 240.435 | 0.8415 | 105.190 |
| +3 | 1603.6875 | 186.939 | 1247.3125 | 240.351 | 0.8412 | 105.153 |
| +4 | 1604.2500 | 186.874 | 1247.7500 | 240.266 | 0.8409 | 105.117 |
| +5 | 1604.8125 | 186.808 | 1248.1875 | 240.182 | 0.8406 | 105.080 |
| +6 | 1605.3750 | 186.743 | 1248.6250 | 240.098 | 0.8403 | 105.043 |

## B.7 İki frekansın kombinasyonları

Ionosphere-free kombinasyon $\alpha_1L_1+\alpha_2L_2$, Melbourne-Wübbena kombinasyonu ve geometry-free kombinasyon için ([8. bölüm](08-observation-equations.md)). *Gürültü çarpanı* $\sqrt{\alpha_1^2+\alpha_2^2}$, iki frekansın gürültüsü aynıysa ionosphere-free kombinasyonun gürültüsünün tek bir frekansınkinden kaç kat büyük olduğunu söyler.
$\lambda_{WL}=c/(f_1-f_2)$ ve $\lambda_{NL}=c/(f_1+f_2)$, wide-lane ve narrow-lane dalga boylarıdır.

| çift | $(f_1/f_2)^2$ | $\alpha_1$ | $\alpha_2$ | gürültü çarpanı | $\lambda_{WL}$ [m] | $\lambda_{NL}$ [mm] | metre kod gürültüsü başına $\sigma_{MW}$ [çevrim] | TECU başına $P_2-P_1$ [m] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| GPS L1/L2 | 1.6469 | 2.546 | −1.546 | 2.98 | 0.862 | 106.95 | 0.83 | 0.1051 |
| GPS L1/L5 | 1.7933 | 2.261 | −1.261 | 2.59 | 0.751 | 108.94 | 0.95 | 0.1288 |
| GPS L2/L5 | 1.0888 | 12.255 | −11.255 | 16.64 | 5.861 | 124.70 | 0.12 | 0.0238 |
| Galileo E1/E5a | 1.7933 | 2.261 | −1.261 | 2.59 | 0.751 | 108.94 | 0.95 | 0.1288 |
| Galileo E1/E5b | 1.7032 | 2.422 | −1.422 | 2.81 | 0.814 | 107.74 | 0.88 | 0.1142 |
| Galileo E5b/E5a | 1.0529 | 19.920 | −18.920 | 27.47 | 9.768 | 125.77 | 0.07 | 0.0146 |
| Galileo E1/E6 | 1.5178 | 2.931 | −1.931 | 3.51 | 1.011 | 105.04 | 0.70 | 0.0841 |
| BeiDou B1I/B3I | 1.5145 | 2.944 | −1.944 | 3.53 | 1.025 | 105.95 | 0.69 | 0.0851 |
| BeiDou B1I/B2I | 1.6724 | 2.487 | −1.487 | 2.90 | 0.847 | 108.30 | 0.84 | 0.1112 |
| BeiDou B1C/B2a | 1.7933 | 2.261 | −1.261 | 2.59 | 0.751 | 108.94 | 0.95 | 0.1288 |
| GLONASS G1/G2, $k=0$ | 1.6531 | 2.531 | −1.531 | 2.96 | 0.842 | 105.26 | 0.85 | 0.1026 |

Okuma örnekleri. Galileo E1/E5a'nın gürültüsü GPS L1/L2'ninkinden azdır, çünkü frekanslar birbirinden daha uzaktır. L2/L5 çiftinin wide-lane'i neredeyse 6 m'dir ve tam sayısı hemen bulunur, ama ionosphere-free kombinasyonu tek bir fazdan 17 kat daha gürültülü olurdu. 0.5 m'lik kod gürültüsüyle GPS L1/L2'nin Melbourne-Wübbena
kombinasyonunun gürültüsü $0.5\cdot0.83=0.4$ wide-lane çevrimidir; Galileo E5b/E5a için 0.04 çevrimdir.

## B.8 Hatalar ne kadar büyüktür?

5° yükseklik açısının üstündeki bir uydu için, metre cinsinden uzaklık olarak büyüklük mertebeleri ([Kouba, 2015][kouba-2015], 5. kısım). "Geriye kalan", hassas ürünlerle yapılan PPP'deki alışılmış işlemlerden sonra kalan miktardır.

### Uydu

| neden | büyüklük | geriye kalan | bölüm |
|---|---|---|---|
| saat hatası | 300 km'ye (1 ms) kadar | yayın: yaklaşık 1 m; hassas: 2 ile 3 cm arası | [7](07-orbits.md) |
| eliptik yörünge, görelilik | GPS için 14 m'ye kadar (dışmerkezlik 0.02) | hiçbir şey | [7](07-orbits.md) |
| yörünge | yayın: 1 ile 2 m arası | hassas: 2 ile 3 cm arası | [7](07-orbits.md) |
| antenin uydu üzerindeki konumu | 0.5 ile 3 m arası | mm | [11](11-antennas.md) |
| tutulma sırasında duruş | 1 dm'ye kadar | duruş dosyasıyla mm | [11](11-antennas.md) |
| kod bias'ları | 10 m'ye kadar | dm | [8](08-observation-equations.md) |
| faz bias'ları | yarım çevrime kadar | bir çevrimin yüzde birkaçı | [19](19-ppp-ar.md) |
| BeiDou-2'nin kod değişimleri | ufuk ile zenit arasında 1.5 m | 1 ile 2 dm arası | [20](20-glonass.md) |
| GPS Block IIF'nin L5 fazı | saatler içinde 12 cm'ye kadar | zamanın fonksiyonu olan bir bias ile 1 ile 2 cm arası | [20](20-glonass.md) |

### Yol

| neden | büyüklük | geriye kalan | bölüm |
|---|---|---|---|
| yolculuk sırasında Dünya'nın dönmesi | 41 m'ye kadar | hiçbir şey | [7](07-orbits.md) |
| iyonosfer, birinci mertebe | 1 ile 100 m arası | iki frekansla hiçbir şey | [10](10-ionosphere.md) |
| iyonosfer, ikinci mertebe | mm'lerden 2 cm'ye | mm | [10](10-ionosphere.md) |
| troposfer, hidrostatik | zenitte 2.3 m, 5°'de 23 m | zenitte mm | [9](09-troposphere.md) |
| troposfer, ıslak | zenitte 0 ile 0.4 m arası | kestirilir, birkaç mm | [9](09-troposphere.md) |
| yatay gradyanlar | 10°'de birkaç cm | kestirilir | [9](09-troposphere.md) |
| görelilik gecikmesi | 1.3 ile 1.9 cm arası | hiçbir şey | [8](08-observation-equations.md) |

### Alıcı ve ölçü yeri

| neden | büyüklük | geriye kalan | bölüm |
|---|---|---|---|
| saat | 300 km'ye kadar | kestirilir | [13](13-single-point-positioning.md) |
| antenin konumu ve deseni | 15 cm'ye kadar | mm | [11](11-antennas.md) |
| phase wind-up | uydunun ya da alıcının her dönüşünde bir dalga boyu | mm | [11](11-antennas.md) |
| katı Yer gelgiti | 30 ya da 40 cm'ye kadar | mm | [12](12-tides.md) |
| okyanus gelgiti yüklemesi | iç kesimlerde mm, kıyıda birkaç cm | mm | [12](12-tides.md) |
| kutup gelgiti | 2 cm'ye kadar | 1 mm'nin altında | [12](12-tides.md) |
| hava ve su yüklemesi | birkaç mm | kalır | [24](24-time-series.md) |
| levha hareketi | yılda 10 cm'ye kadar | koordinatların parçası | [3](03-coordinates.md), [24](24-time-series.md) |
| GLONASS fazı, farklı marka alıcılar | kanal başına birkaç cm'ye kadar | mm | [20](20-glonass.md) |
| kodun multipath'i | dm ile birkaç m arası | ortalamayla yavaş yavaş kaybolur | [11](11-antennas.md) |
| fazın multipath'i | mm'lerden 5 cm'ye (dalga boyunun dörtte biri) | ortalamayla yavaş yavaş kaybolur | [11](11-antennas.md) |
| kodun gürültüsü | 0.1 ile 1 m arası | ortalamayla kaybolur | [6](06-signals.md) |
| fazın gürültüsü | 1 ile 3 mm arası | ortalamayla kaybolur | [6](06-signals.md) |
| bir cycle slip | L1'de 19 cm ve katları | bulunması gerekir | [14](14-data-quality.md) |

### İki alıcı arasında

| neden | uzaklığın her km'si için büyüklük | bölüm |
|---|---|---|
| iyonosfer, sakin | 1 ile 2 mm arası | [18](18-baselines.md), [21](21-network-rtk.md) |
| iyonosfer, etkin | 5 ile 10 mm arası ve daha fazla | [21](21-network-rtk.md) |
| troposfer, modelden sonra | mm'nin onda birkaçı | [18](18-baselines.md) |
| yayın yörüngesi, 2 m hatayla | 0.1 mm | [18](18-baselines.md) |

## B.9 Dönüşümler

### Zamandan uzaklığa

| zaman | ışık hızıyla alınan yol |
|---|---:|
| 1 ns | 0.2998 m |
| 1 µs | 299.79 m |
| 1 ms | 299 792 m |
| sivil GPS kodunun bir chip'i (1/1.023 MHz) | 293.05 m |
| 10.23 MHz'lik bir kodun bir chip'i | 29.305 m |

### Açıdan Dünya'nın yüzeyindeki uzaklığa

| açı | uzaklık |
|---|---:|
| 1° | 111.3 km (ekvator boyunca) |
| 1' | 1855 m |
| 1" | 30.9 m |
| 1 mas (yay saniyesinin binde biri) | 3.1 cm |
| 0.000 000 01° (derecenin sekizinci ondalık basamağı) | 1.1 mm |
| Dünya'nın 1 ms'lik dönmesi | ekvatorda 0.47 m |
| yarıçapın $10^{-9}$ katı (ölçekte 1 ppb) | 6.4 mm |

Boylam doğrultusunda uzaklıklar $\cos\varphi$ ile çarpılmalıdır.

### Hızlar

| ne | değer |
|---|---:|
| ekvatordaki bir nokta, Dünya'nın dönmesiyle | 465 m/s |
| yörüngesindeki uydu: GLONASS, GPS, BeiDou MEO, Galileo | 3.95, 3.87, 3.78, 3.67 km/s |
| yer sabit uydu | 3.07 km/s |
| bakış doğrultusunda 1 m/s'nin Doppler kayması karşılığı: L1, L2, L5 | 5.26, 4.09, 3.92 Hz |

### Atmosfer

| ne | değer |
|---|---:|
| 1 hPa hava basıncı | 2.28 mm zenit hidrostatik gecikmesi |
| 1013 hPa | 2.31 m zenit hidrostatik gecikmesi |
| 1 mm yoğuşabilir su buharı (precipitable water) | yaklaşık 6.5 mm zenit ıslak gecikmesi |
| 1 TECU | L1'de 16.2 cm, L2'de 26.7 cm, L5'te 29.1 cm |
| 1 TECU | L1'de 0.54 ns |
| $P_2-P_1$ farkının 1 ns'si (GPS L1/L2) | 2.85 TECU |

### Olasılık

| normal dağılım | değer |
|---|---:|
| $\pm1\sigma$, $\pm2\sigma$, $\pm3\sigma$ içinde | %68.3, %95.4, %99.7 |
| değerlerin %95'inin içinde bulunduğu aralık | $\pm1.96\sigma$ |
| mutlak değerin medyanı | $0.6745\sigma$ |
| rastgele sayıların en yakın tam sayıya uzaklığının RMS değeri | 0.289 |

## B.10 Ne kadar doğruluk beklenir

pygnsslab ile ölçülmüştür. Aksi belirtilmedikçe, jeodezik alıcısı olan ve gökyüzünü engelsiz gören istasyonlardaki RMS hatalardır. Ölçümlerin koşulları için ilgili bölümlere bakın.

| yöntem | doğu | kuzey | yukarı | bölüm |
|---|---:|---:|---:|---|
| tek frekansın kodu, iyonosfer haritasıyla, her epok | 0.47 m | 0.61 m | 1.50 m | [13](13-single-point-positioning.md) |
| Doppler kaymasından hız, üç sistem, 1 s | 2.3 mm/s | 2.7 mm/s | 6.0 mm/s | [13](13-single-point-positioning.md) |
| PPP, tek frekans, 24 h statik | 24 mm | 25 mm | 61 mm | [16](16-uncombined-ppp.md) |
| PPP, tek frekans, bir saatten sonra her epok | 59 mm | 60 mm | 131 mm | [16](16-uncombined-ppp.md) |
| PPP, gerçel sayı ambiguity'ler, 1 h statik | 17.8 mm | 7.4 mm | 19.1 mm | [15](15-precise-point-positioning.md) |
| PPP, gerçel sayı ambiguity'ler, 24 h statik | 1.9 mm | 0.9 mm | 4.3 mm | [15](15-precise-point-positioning.md) |
| tam sayılarla PPP, 30 min statik | 4.0 mm | 4.0 mm | 15.3 mm | [19](19-ppp-ar.md) |
| tam sayılarla PPP, 1 h statik | 3.4 mm | 3.2 mm | 13.0 mm | [19](19-ppp-ar.md) |
| tam sayılarla PPP, 24 h statik | 0.6 mm | 1.0 mm | 5.1 mm | [19](19-ppp-ar.md) |
| 150 m'ye kadar baz, her epok | 1.3 ile 3.1 mm arası | 1.8 ile 2.8 mm arası | 3.2 ile 8.8 mm arası | [18](18-baselines.md) |
| 2 ile 10 km arası baz, her epok | 4.9 ile 8.6 mm arası | 5.7 ile 6.4 mm arası | 14.5 ile 18.2 mm arası | [18](18-baselines.md) |
| 42 km'lik baz, her epok, yalnızca GPS | 6.6 mm | 10.6 mm | 21.4 mm | [18](18-baselines.md) |
| baz ağı, 4 h'lik altı oturum, dengelenmiş | 0.9 mm | 0.6 mm | 3.9 mm | [22](22-network-adjustment.md) |
| bir istasyonun hızı, dört yıl, ayda bir gün | 0.12 mm/yıl | 0.24 mm/yıl | 0.61 mm/yıl | [24](24-time-series.md) |

(PPP: GPS ve Galileo. Son satır, aynı yörüngeleri kullanan bir analiz merkeziyle karşılaştırmadır.)

**İlk tam sayılara kadar ne kadar süre geçer?** Sıfırdan başlatmaların (cold start) medyanı, dakika cinsinden:

| yöntem | süre | bölüm |
|---|---:|---|
| tam sayılarla PPP, yalnızca GPS | 23 | [19](19-ppp-ar.md) |
| tam sayılarla PPP, GPS ve Galileo | 9 ile 10 arası | [19](19-ppp-ar.md) |
| aynısı, BeiDou-3 ve daha hızlı kurallarla | 6 ile 7 arası | [19](19-ppp-ar.md) |
| baz, 35 km, alıcı hareketliymiş gibi işlenince | 13 | [21](21-network-rtk.md) |
| ağ RTK'sı, düzlem | 2.5 | [21](21-network-rtk.md) |

**Atmosfer** ([23. bölüm](23-atmosphere-sounding.md)): zenit gecikmesi, bir analiz merkezine göre 3.6 mm RMS; yoğuşabilir su buharı, bir hava durumu modeline göre 2.1 mm RMS; alıcı bias'ları, bir iyonosfer haritasıyla 0.1 ile 0.2 ns arası.

## B.11 Tabloların hesaplanması

B.5 ile B.7 arasındaki kısımlarda bulunan her sayı yalnızca frekanstan çıkar. Herhangi bir frekans çifti için bir satır:

```python
import math

c, K = 299792458.0, 40.3082                      # speed of light, constant of the ionosphere (B.1)

def pair(name, f1, f2):
    a1 = f1 ** 2 / (f1 ** 2 - f2 ** 2)           # ionosphere-free coefficients
    a2 = 1 - a1
    wide, narrow = c / (f1 - f2), c / (f1 + f2)
    mw = math.hypot(f1, f2) / (f1 + f2) / wide   # noise of Melbourne-Wuebbena from 1 m of code noise [cycles]
    p4 = K * 1e16 * (1 / f2 ** 2 - 1 / f1 ** 2)  # P2 - P1 for 1 TECU [m]
    print(f"{name:15s} {a1:7.3f} {a2:8.3f} {math.hypot(a1, a2):6.2f} {wide:7.3f} m {1e3 * narrow:7.2f} mm {mw:5.2f} {p4:7.4f} m")

pair("GPS L1/L2", 1575.42e6, 1227.60e6)
pair("Galileo E1/E5a", 1575.42e6, 1176.45e6)
pair("GLONASS k = 0", 1602.0e6, 1246.0e6)
```

```text
GPS L1/L2         2.546   -1.546   2.98   0.862 m  106.95 mm  0.83  0.1051 m
Galileo E1/E5a    2.261   -1.261   2.59   0.751 m  108.94 mm  0.95  0.1288 m
GLONASS k = 0     2.531   -1.531   2.96   0.842 m  105.26 mm  0.85  0.1026 m
```

Şimdi de elipsoit, görelilik sabiti ve birkaç dönüşüm, yazılımın sabitleriyle karşılaştırılarak:

```python
from pygnsslab import constants, gnss

a, f = 6378137.0, 1 / 298.257223563
print(f"semi-minor axis {a * (1 - f):.4f} m, e^2 = {f * (2 - f):.12f}, difference to pygnsslab {f * (2 - f) - constants.WGS84_E2:.1e}")
print(f"F = {-2 * math.sqrt(3.986005e14) / c ** 2:.9e} s/sqrt(m), in pygnsslab {constants.F_REL:.9e}")
print(f"1 mas on the surface: {1e3 * math.radians(1 / 3.6e6) * a:.1f} mm")
print(f"1 TECU on L1: {K * 1e16 / gnss.frequency('G', '1') ** 2:.4f} m, 1 ns: {c * 1e-9:.4f} m")
print(f"G1 at channel -7: {gnss.frequency('R', '1', -7) / 1e6} MHz, wavelength {1e3 * gnss.wavelength('R', '1', -7):.3f} mm")
```

```text
semi-minor axis 6356752.3142 m, e^2 = 0.006694379990, difference to pygnsslab 0.0e+00
F = -4.442807633e-10 s/sqrt(m), in pygnsslab -4.442807633e-10
1 mas on the surface: 30.9 mm
1 TECU on L1: 0.1624 m, 1 ns: 0.2998 m
G1 at channel -7: 1598.0625 MHz, wavelength 187.597 mm
```

## Nerede kullanılıyor

* `constants`: fiziksel sabitler, sistem başına `GM` ve `OMEGA_E`, elipsoit, `F_REL`, `K_IONO`.
* `gnss`: `FREQUENCIES`, `frequency`, `wavelength`, `BAND_NAMES`, `iono_free_coefficients`, `wide_lane_wavelength`, `narrow_lane_wavelength`.
* `gtime`: zaman ölçeklerinin başlangıç epokları ve aralarındaki farklar, artık saniye tablosu.

## Okuma önerileri

* [IS-GPS-200][is-gps-200], [IS-GPS-705][is-gps-705]: GPS'in sabitleri ve frekansları.
* [Galileo OS SIS ICD][galileo-icd]: Galileo.
* [BeiDou ICD][beidou-icd]: BeiDou.
* [GLONASS ICD][glonass-icd]: GLONASS.
* [Petit ve Luzum (2010)][petit-luzum-2010]: IERS Konvansiyonları, Dünya'nın sabitleri.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[epsg]: appendix-e-bibliography.md#epsg
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-gps-705]: appendix-e-bibliography.md#is-gps-705
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[moritz-2000]: appendix-e-bibliography.md#moritz-2000
[navic-icd]: appendix-e-bibliography.md#navic-icd
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
