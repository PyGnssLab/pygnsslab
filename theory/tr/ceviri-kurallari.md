# Türkçe baskının çeviri kuralları

Bu dosya kitabın bölümü değildir. Türkçe metni yazan ve güncelleyen herkes aynı dili ve aynı terimleri kullansın diye durur.
Nasıl çalışıldığı `theory/translation.py` dosyasının başında anlatılır.

## Dil

* Anlatım Türkçe, terimler tanıdık kalsın. Cümleyi kelime kelime çevirme; aynı bilgiyi bir Türk hocanın ders anlatırken kuracağı cümleyle ver. Uzun İngilizce
  cümleyi gerekirse ikiye böl. Hiçbir bilgi, koşul, sayı veya uyarı eksilmesin; hiçbir şey eklenmesin.
* Aralıklar: "5 ila 10 cm" ya da "5 ile 10 cm arası". Epok sözcüğü yumuşamaz: epoku, epokun. Residual kalın ünlüyle çekilir: residual'lar.
* Sade ve kısa yaz. Genel doğrular geniş zamanla ("faz birkaç milimetre hassasiyetle ölçülür"), metnin o anda yaptıkları şimdiki zamanla ("şimdi aynı hesabı
  gerçek veriyle yapıyoruz") anlatılır. Kitap "biz" diye konuşur, okura "siz" diye seslenir. Alıştırmalar "hesaplayın", "gösterin" diye emir kipindedir.
* Çeviri kokan kalıplardan kaçın: "bu ... olarak adlandırılır" yerine "buna ... denir"; "tarafından yapılır" yerine etken cümle; gereksiz "bir" ve "olan" yok.
* Uzun tire (—) kullanma. Nokta, virgül, iki nokta ve parantez yeter.

## Sayılar, birimler, formüller

* **Ondalık ayraç her zaman noktadır**: 0.5 mm, 3.29. Sayının içine asla virgül konmaz. Binlikler İngilizce metindeki gibi boşlukla yazılır: 26 560 km.
* İngilizce metinde rakamla yazılan her sayı Türkçede de aynı rakamla, yazıyla yazılan sayı yazıyla kalır. Yüzde işareti başa gelir: "95 %" -> "%95".
* Tarih: "9 April 2024" -> "9 Nisan 2024". Birimler değişmez (m, mm, km, s, h, Hz, TECU, ppm).
* `$...$` arasındaki formüller, `...` arasındaki kod, bağlantı adresleri `(03-coordinates.md#34-...)`, atıf anahtarları `[marini-1972]` ve şekil yolları **harfi harfine aynı
  kalır**. Bağlantının köşeli parantez içindeki görünen metni çevrilir: `[chapter 6](06-signals.md)` -> `[6. bölüm](06-signals.md)`. Bağlantı adresindeki `#...` kısmını
  değiştirme, araç onu Türkçe başlığa kendisi bağlar.
* Atıflar olduğu gibi kopyalanır: `([Petit and Luzum, 2010][petit-luzum-2010], chapter 7)` -> `([Petit and Luzum, 2010][petit-luzum-2010], 7. bölüm)`. "and" ve "et al." sözcüklerini araç değiştirir.
* Program ve çıktıları çevrilmez. Metin bir çıktıdaki İngilizce sözcükten söz ediyorsa sözcük tırnak içinde aynen kalır.
* `**kalın**`, `*italik*`, madde işaretleri, tablo satır ve sütun sayısı ve başlık düzeyi (`##`) aynı kalır. Başlığın numarası da kalır: `## 9.3 ...`.

## Değişmeden kalan terimler

Kısaltmalar ve adlar: GNSS, GPS, Galileo, GLONASS, BeiDou, QZSS, NavIC, RTK, PPP, PPP-AR, PPP-RTK, SPP, VRS, FKP, MAC, DOP, PDOP, ZTD, ZHD, ZWD, TEC, STEC, VTEC, TECU, ROT, ROTI, PWV, IWV, PCO, PCV, ARP, OSB, DSB, DCB, TGD,
BGD, ISB, IFCB, FCB, LAMBDA, ILS, ADOP, RMS, RINEX, SP3, ANTEX, SINEX, IONEX, ORBEX, BLQ, ITRF, ETRF, IGS20, IGS, CODE, EPN, UTC, TAI, GPST, UT1, TT, GMST, ECEF, ENU, UTM, VMF1, VMF3, GPT2w, GPT3, C/N0, CDMA, FDMA.
Ek, kısaltmanın okunuşuna göre kesme işaretiyle gelir: GPS'in, RTK'da, PPP'nin, ZTD'nin, CODE'un.

İngilizce kalan terimler (yerleşik Türkçesi olmayan ya da karışıklık doğuranlar). Bunlar cümlede Türkçe eklerle kullanılır: ambiguity'ler, cycle slip'i, pseudorange'ler:

| terim | not |
|---|---|
| ambiguity | "belirsizlik" yazma; belirsizlik *uncertainty* demektir. integer ambiguity = tam sayı ambiguity, ambiguity resolution = ambiguity çözümü |
| float, fixed | float çözüm, fixed çözüm, fixed epoklar; "to fix the ambiguities" = ambiguity'leri çözmek (tam sayıya sabitlemek) |
| cycle slip, slip | cycle slip; ardından kısaca slip |
| pseudorange, code | pseudorange; code observation = kod ölçüsü |
| multipath, wind-up (phase wind-up) | |
| wide-lane, narrow-lane, extra-wide-lane | |
| ionosphere-free, geometry-free | ionosphere-free kombinasyon |
| bias | alıcı bias'ı, faz bias'ları |
| residual, innovation, outlier | outlier ilk geçişte "outlier (kaba hatalı ölçü)" |
| base, rover, moving base | base istasyonu |
| ratio test, bootstrapping, pull-in region, success rate = başarı oranı | |
| random walk, flicker noise | white noise = beyaz gürültü |
| smoother, smoothing | ilk geçişte "smoother (geriye doğru yumuşatma)" |
| pierce point, mapping function | mapping function = mapping fonksiyonu |
| yaw steering, noon turn, midnight turn | noon turn ilk geçişte "noon turn (öğle dönüşü)" |
| chip, spread spectrum, tracking loop | |
| nuisance parameter, null space, pseudo-observation | null space = sıfır uzayı, pseudo-observation = sanal ölçü |
| heading, pitch, roll | ilk geçişte kısa açıklama |
| shift, loop | loop (ağda) = lup, misclosure = kapanma hatası |

## Türkçesi kullanılan terimler

Bir bölümde ilk geçtiğinde, İngilizcesi alanda yaygınsa parantez içinde verilir: "dengeleme (adjustment)". Sonra yalnız Türkçesi.

| İngilizce | Türkçe |
|---|---|
| satellite, receiver, antenna, signal, station | uydu, alıcı, anten, sinyal, istasyon |
| constellation | uydu sistemi |
| carrier, carrier phase, phase, wavelength, frequency | taşıyıcı, taşıyıcı faz, faz, dalga boyu, frekans |
| observation, measurement | ölçü; observation equation = gözlem denklemi |
| epoch, session, arc | epok, oturum, ark |
| range, distance | uzaklık (range), mesafe |
| receiver clock error, satellite clock error | alıcı saat hatası, uydu saat hatası |
| orbit, ephemeris, broadcast ephemeris, navigation message | yörünge, efemeris, yayın efemerisi, navigasyon mesajı |
| precise products, analysis centre, latency | hassas ürünler, analiz merkezi, gecikme süresi |
| delay, group delay, hardware delay | gecikme, grup gecikmesi, donanım gecikmesi |
| troposphere, hydrostatic delay, wet delay, gradient | troposfer, hidrostatik gecikme, ıslak gecikme, gradyan |
| ionosphere, electron content, scintillation, plasma bubble | iyonosfer, elektron içeriği, sintilasyon, plazma kabarcığı |
| elevation, elevation mask, azimuth, zenith, nadir | yükseklik açısı, yükseklik açısı sınırı (elevation mask), azimut, zenit, nadir |
| height, up, east, north, horizontal, vertical | yükseklik, yukarı, doğu, kuzey, yatay, düşey |
| antenna phase centre, attitude, eclipse | anten faz merkezi, duruş (attitude), tutulma |
| tide, solid Earth tide, ocean tide loading, pole tide, loading | gelgit, katı Yer gelgiti, okyanus gelgiti yüklemesi, kutup gelgiti, yükleme |
| Earth | Dünya; kalıplaşmış adlarda Yer (katı Yer gelgiti, yer merkezli) |
| least squares, adjustment, weight, weighting | en küçük kareler, dengeleme, ağırlık, ağırlıklandırma |
| estimate, estimation, parameter, unknown | kestirim, kestirmek, parametre, bilinmeyen |
| design matrix, normal equations, covariance, correlation, variance | tasarım matrisi, normal denklemler, kovaryans, korelasyon, varyans |
| standard deviation, uncertainty, noise, coloured noise | standart sapma, belirsizlik, gürültü, renkli gürültü |
| accuracy, precision, reliability | doğruluk, hassasiyet, güvenilirlik |
| degrees of freedom, redundancy | serbestlik derecesi, redundancy (fazla ölçü sayısı) |
| rank defect, constraint, datum, free network | rank eksikliği, koşul, datum, serbest ağ |
| Kalman filter, state, gain, process noise, prediction, update | Kalman filtresi, durum, kazanç, süreç gürültüsü, öngörü, güncelleme |
| convergence, linearisation, iteration | yakınsama, doğrusallaştırma, iterasyon |
| integer, rounding, decorrelation | tam sayı, yuvarlama, dekorelasyon |
| baseline, network, reference satellite | baz, ağ, referans uydu |
| single, double, triple difference | tekli, ikili, üçlü fark |
| error ellipse, critical value, test | hata elipsi, kritik değer, test |
| reference frame, reference system, plate motion | referans çerçevesi, referans sistemi, levha hareketi |
| ellipsoid, geoid, map projection, central meridian | elipsoit, jeoit, harita projeksiyonu, orta meridyen |
| time series, velocity, trend, step, seasonal motion | zaman serisi, hız, trend, atlama (step), mevsimlik hareket |
| leap second, sidereal day, time scale, relativity | artık saniye, yıldız günü, zaman ölçeği, görelilik |
| grid, interpolation, polynomial, series | grid, enterpolasyon, polinom, seri |
| static, kinematic, real time, post-processing | statik, kinematik, gerçek zamanlı, sonradan işleme (post-processing) |
| software, engine, program, default | yazılım, hesap motoru, program, varsayılan |
| cycle, fractional part, offset | çevrim, kesirli kısım, ofset |
| emission, reception, time tag, line of sight, range rate | gönderilme anı, alınma anı, zaman etiketi, bakış doğrultusu, uzaklığın değişim hızı |
| relative positioning, single point positioning, uncombined | bağıl konum belirleme, tek noktadan konum belirleme (SPP), uncombined |
| inertial, Earth-fixed, geostationary, marker | inersiyal, Dünya'ya bağlı, yer sabit, nokta işareti |
| misfit, levelling (of the phase to the code), simulation | uyumsuzluk, düzeye oturtma, simülasyon |
| integrated / precipitable water vapour | integre su buharı / yoğuşabilir su buharı |
| tidal constituent, spring tide, neap tide | harmonik, büyük gelgit, küçük gelgit |

## Yinelenen başlıklar ve kalıplar

| İngilizce | Türkçe |
|---|---|
| chapter 6, section 9.3, appendix A, figure, table | 6. bölüm, 9.3 kısmı (ek alınca: 9.3 kısmında), ek A, şekil, tablo |
| Summary | Özet |
| Exercises | Alıştırmalar |
| Where this is used | Nerede kullanılıyor |
| Further reading | Okuma önerileri |
| Common mistakes | Sık yapılan hatalar |
| What accuracy to expect | Ne kadar doğruluk beklenir |
| (Computer), (Proof), (demanding) | (Bilgisayar), (Kanıt), (zor) |
| Example. | Örnek. |
| Where this is used, "implements section 14.3" | "14.3 kısmını uygular" |
| the software, pygnsslab | yazılım, pygnsslab (küçük harfle) |

Sözlükte (ek C) terimin İngilizcesi kalın yazılı ve alfabetik sırada kalır, ardından varsa Türkçesi parantez içinde gelir:
`* **least squares** (en küçük kareler) - ...`. Böylece ek C aynı zamanda İngilizce-Türkçe terim sözlüğüdür.
