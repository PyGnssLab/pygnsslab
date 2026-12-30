# 23. Su buharı ve elektron içeriği

Önceki bütün bölümlerde atmosfer bir düşmandı. Konumun doğru çıkması için gecikmelerini modellemek, elimine etmek ya da kestirmek gerekiyordu. Ama kestirilmiş bir gecikme aynı
zamanda bir ölçümdür. Bir gün boyunca duran bir alıcı konumunu milimetresine kadar bilir; uzaklıklarda o zaman belirsiz kalan şey, üzerindeki hava ve plazmadır. Bu bölüm hataları
sonuca çeviriyor: havada ne kadar su var, iyonosferde ne kadar elektron var ve iyonosfer ne kadar hareketli. [9. bölüm](09-troposphere.md), [10. bölüm](10-ionosphere.md),
[15. bölüm](15-precise-point-positioning.md) ve [16. bölüm](16-uncombined-ppp.md) üzerine kuruludur.

## 23.1 İlke

Bir kentin üzerindeki su buharını bilmek isteyen meteorolog bir balon bırakır, en iyi durumda günde iki kez. GNSS istasyonu ise bunu sürekli, her havada ve ek maliyet olmadan
ölçer ([Bevis vd., 1992][bevis-1992]). Bunun bedeli, bir profil değil yalnızca bütün yükseklik boyunca bir toplam ölçmesidir.

| büyüklük | neyden elde edilir | ayrıca ne bilinmelidir |
|---|---|---|
| sütundaki su buharı | toplam zenit gecikmesi | antendeki hava basıncı, buharın ortalama sıcaklığı |
| elektron içeriği | eğik iyonosfer gecikmeleri | uyduların ve alıcının kod bias'ları |
| iyonosferin hareketliliği | faz farkının değişimi | hiçbir şey |

Tablo, gizli güçlüğün büyüklüğüne göre sıralanmıştır. Suyun yol açtığı gecikme bütün gecikmenin yalnızca %2 ile %12'si kadardır; bu yüzden geri kalan büyük kısım çok doğru biçimde
çıkarılmalıdır. Elektron içeriğini bias'lar sınırlar. Son büyüklükte ise bütün sabitler birbirini götürür.

## 23.2 Gecikmeden suya

### Islak gecikmeyi ayırmak

Statik PPP, toplam zenit gecikmesini (ZTD) her epokta birkaç milimetreye kadar verir. [9. bölüm](09-troposphere.md) bunun bir hidrostatik ve bir ıslak kısmın toplamı olduğunu göstermişti
([Saastamoinen, 1972][saastamoinen-1972]; [Davis vd., 1985][davis-1985]):

```math
\text{ZTD}=\text{ZHD}+\text{ZWD},\qquad \text{ZHD}=\frac{0.0022768\,P}{1-0.00266\cos2\varphi-0.28\times10^{-6}h}, \tag{23.1}
```

Burada $P$, antendeki hava basıncıdır (hPa). Havanın bütün ağırlığı barometrenin üzerindedir ve hidrostatik gecikmeyi bu ağırlık belirler. Yoğunluğun ve sıcaklığın yükseklikle nasıl
dağıldığı önemli değildir.

Demek ki ıslak gecikme, hPa başına $2.28$ mm çıkardıktan sonra geriye kalandır. Basınçtaki 1 hPa hata onu 2.3 mm değiştirir. Bu az görünür, ama ıslak gecikmenin kendisi yalnızca 5 ile 30 cm
arasındadır.

Ayırma neden PPP'nin içinde değil de burada yapılıyor? Filtrede başta verilen (a priori) hidrostatik gecikmenin tam doğru olması gerekmez, çünkü hatasını kestirilen ıslak kısım üstlenir. İyi belirlenen
yalnızca *toplamdır*. Bu yüzden toplamı PPP'den alıyor ve ondan olabildiğince iyi bir hidrostatik gecikme çıkarıyoruz.

### Q çarpanının türetilmesi

Ne kadar su bir santimetrelik gecikme yapar? Islak gecikme, (9.15) integralinin yükseklik boyunca alınmış halidir:

```math
\text{ZWD}=10^{-6}\int\left(k_2'\,\frac eT+k_3\,\frac e{T^2}\right)dh , \tag{23.2}
```

Burada $e$ buharın kısmi basıncı, $T$ sıcaklıktır. Su buharı ideal bir gazdır, bu yüzden $e=\rho_vR_vT$ olur; $\rho_v$ yoğunluğu, $R_v=461.5$ J/(kg K) ise gaz sabitidir. Aradığımız,
*integre su buharı* (integrated water vapour, IWV), yani bir metrekarenin üzerindeki suyun kütlesidir:

```math
\text{IWV}=\int\rho_v\,dh=\frac1{R_v}\int\frac eT\,dh . \tag{23.3}
```

Öyleyse (23.2) ifadesinin birinci kısmı $10^{-6}k_2'R_v \text{IWV}$ olur. İkinci kısımda $e/T$ yerine $e/T^2$ vardır. Tam da bu amaçla tanımlanmış olan, (9.18)'deki $T_m$ ortalama sıcaklığını
kullanıyoruz:

```math
T_m=\frac{\int(e/T)\,dh}{\int(e/T^2)\,dh}
\quad\Rightarrow\quad
\int\frac e{T^2}\,dh=\frac1{T_m}\int\frac eT\,dh=\frac{R_v}{T_m}\,\text{IWV}. \tag{23.4}
```

İki kısım birlikte şunu verir:

```math
\text{ZWD}=10^{-6}R_v\left(k_2'+\frac{k_3}{T_m}\right)\text{IWV} . \tag{23.5}
```

Genellikle kütle değil, su yere yoğuşsaydı oluşacak su yüksekliği verilir: *yoğuşabilir su buharı* (precipitable water vapour, PWV). Sıvı suyun yoğunluğu $\rho_w=1000$ kg/m³ ile
$\text{PWV}=\text{IWV}/\rho_w$ olur. Metrekare başına bir kilogram, bir milimetredir. Sonuç, iki uzunluk arasında bir orantıdır ([Askne ve Nordius, 1987][askne-nordius-1987]; [Bevis vd., 1994][bevis-1994]):

```math
\text{PWV}=Q\cdot\text{ZWD},\qquad Q=\frac{10^6}{\rho_w\,R_v\,(k_3/T_m+k_2')} . \tag{23.6}
```

Sabitler birbiriyle tutarlı birimlerde olmalıdır. $k_2'=22.1$ K/hPa $=0.221$ K/Pa ve $k_3=3.739\times10^5$ K²/hPa $=3739$ K²/Pa ([Bevis vd., 1994][bevis-1994]) ile $T_m=273$ K alınca:

```math
\frac{k_3}{T_m}+k_2'=13.70+0.22=13.92\ \text{K/Pa},\qquad Q=\frac{10^6}{1000\cdot461.5\cdot13.92}=0.156 . \tag{23.7}
```

Yani 6.4 mm gecikme 1 mm suya karşılık gelir. Türetmeyi, her şeyini bildiğimiz bir atmosferle, çarpanı da yazılımınkiyle karşılaştırarak denetliyoruz:

```python
import numpy as np
from pygnsslab.atmosphere import conversion_factor

RV, K2P, K3 = 461.522, 0.221, 3739.0                                  # J/(kg K), K/Pa, K^2/Pa
h = np.linspace(0, 12000, 24001)                                      # height [m]
T = 288.15 - 0.0065 * h                                               # temperature [K]
e = 1200.0 * np.exp(-h / 2100.0)                                      # partial pressure of the vapour [Pa]
iwv = np.trapezoid(e / (RV * T), h)                                   # (23.3), kg per square metre = mm of water
zwd = 1e-6 * np.trapezoid(K2P * e / T + K3 * e / T**2, h)              # (23.2)
tm = np.trapezoid(e / T, h) / np.trapezoid(e / T**2, h)                # (23.4)
Q = 1e6 / (1000 * RV * (K3 / tm + K2P))
print(f"water {iwv:.3f} mm;  wet delay {1e3 * zwd:.2f} mm;  Tm {tm:.2f} K;  Q {Q:.5f} (software {float(conversion_factor(tm)):.5f})")
print(f"water from the delay: {1e3 * Q * zwd:.3f} mm")
```

```text
water 19.855 mm;  wet delay 127.35 mm;  Tm 273.38 K;  Q 0.15590 (software 0.15590)
water from the delay: 19.855 mm
```

![Yüksekliğe göre su buharı yoğunluğu ve sıcaklık; ortalama sıcaklık yaklaşık iki kilometredeki sıcaklıktır](figures/ch23-profile.svg)

*Örneğin profili. Gölgeli alan integre su buharıdır. $T_m$ ortalama sıcaklığı buharla ağırlıklandırılmış bir ortalamadır, bu yüzden buharın çoğunun bulunduğu yüksekliğe aittir.*

### Ortalama sıcaklık

Profilin hesaba girdiği tek yer $T_m$ değeridir, o da zayıf biçimde. $T_m$ değeri $\delta T$ kadar yanlışsa:

```math
\frac{\delta Q}{Q}=\frac{k_3/T_m}{k_3/T_m+k_2'}\,\frac{\delta T}{T_m}\approx\frac{\delta T}{T_m} : \tag{23.8}
```

5 K, %1.8 eder, yani 20 mm'de 0.4 mm. Bunun için balona gerek yoktur. Yerdeki $T_s$ sıcaklığı yeter. [Bevis vd. (1992)][bevis-1992] binlerce balon ölçümünü karşılaştırıp şunu buldu:

```math
T_m\approx70.2+0.72\,T_s , \tag{23.9}
```

İkisi de kelvin cinsindendir. Tek tek değerler bu doğrunun çevresinde 5 K kadar saçılır. Öteki kaynaklar şunlardır:

* GPT3 ([Landskron ve Böhm, 2018a][landskron-bohm-2018a]) gibi **ampirik bir model**; $T_m$ değerinin ortalama mevsimlik gidişini dünya çapında bir grid üzerinde içerir ([9. bölüm](09-troposphere.md)),
* **bir hava modeli.**

### Basınç nereden gelir

Kritik girdi budur. Yazılım iki kaynak bilir.

**İstasyondaki bir barometre.** Verisi istasyonun meteoroloji dosyasındadır. Sensör çoğu zaman antenin birkaç metre üstünde ya da altındadır ve basınç metre başına yaklaşık 0.12 hPa düşer. $\Delta h$
yükseklik farkı (anten eksi sensör) ile düzeltme (9.33)'tür:

```math
P=P_s\,\bigl(1-2.26\times10^{-5}\,\Delta h\bigr)^{5.225} . \tag{23.10}
```

**Bir hava modeli.** VMF3 mapping fonksiyonunun dosyalarında, ECMWF hava modelinden gelen hidrostatik zenit gecikmesi bulunur ([Landskron ve Böhm, 2018a][landskron-bohm-2018a]). Bunu (23.1)'deki çarpana
bölünce antendeki basıncı elde ederiz. Ampirik modeller burada işe yaramaz. Onlar mevsimin ortalama basıncını bilir; hava değiştiğinde gerçek basınç bundan 10 ya da 20 hPa sapar. Bu, 7 mm'ye kadar
su demek olurdu.

### Bir sabit ve sonuçları

Burada sabitler üzerine bir ders var. (23.1)'deki 0.0022768 çarpanı, $k_1=77.604$ K/hPa ([Thayer, 1974][thayer-1974]) ile $10^{-6}k_1R_d/g_m$ ifadesidir. Bu sabitin yayımlanmış başka bir değeri
$k_1=77.689$ K/hPa'dır ([Rüeger, 2002][rueger-2002]). İkisi arasında %0.11 fark vardır. Konum belirlemede bu farkı kimse fark etmez, çünkü kestirilen ıslak gecikmeye gider. Ama 2.3 m'nin %0.11'i 2.5 mm
gecikme ya da 0.4 mm su eder, hem de hep aynı yönde.

Bu yalnızca kuram değildir. VMF3'ün hidrostatik gecikmelerinden bulunan basınç, 20 istasyonda başka bir hava analizininkiyle karşılaştırıldığında %0.11 fazla yüksek çıktı. Bu, iki sabitin oranıdır:
$77.689/77.604=1.0011$. Yazılım, basıncı ve ıslak gecikmeyi hesaplamadan önce VMF3'ün hidrostatik gecikmelerini bu orana böler. Bunun ardındaki kural şudur: *Bir hesap zincirindeki bütün sabitler
birbirine ait olmalıdır*. $k_2'$ ve $k_3$ sabitlerinin de birkaç sürümü vardır. Troposfer bölümündekiler, yani 16.5 K/hPa ve 377 600 K²/hPa, $Q$ değerini (23.7)'dekilere göre %0.6 değiştirir; bu, 20 mm
suda 0.1 mm eder.

### Belirsizlik

Üç girdinin hataları birbirinden bağımsızdır, öyleyse:

```math
\sigma^2_{\text{PWV}}=Q^2\Bigl[\sigma^2_{\text{ZTD}}+(2.28\ \tfrac{\text{mm}}{\text{hPa}}\,\sigma_P)^2\Bigr]+\Bigl(\text{PWV}\,\frac{\sigma_{T_m}}{T_m}\Bigr)^2 . \tag{23.11}
```

6 mm, 1 hPa ve 4 K ile, 20 mm su için üç katkı 0.93, 0.36 ve 0.29 mm, hepsi birlikte 1.04 mm olur. Baskın olan zenit gecikmesidir.

### Elle çözülmüş bir örnek

52° kuzeyde ve 150 m yükseklikte bir istasyon. PPP, ZTD = 2.4135 m veriyor. Barometre antenin 12 m altında asılı ve 1001.6 hPa gösteriyor. Sıcaklık 12.0 °C.

1. Antendeki basınç: $1001.6 (1-2.26\times10^{-5}\cdot12)^{5.225}=1001.6\cdot0.998584=1000.18$ hPa.
2. Hidrostatik gecikme: payda $1-0.00266\cos104^\circ-0.000042=1.000602$, buradan $\text{ZHD}=0.0022768\cdot1000.18/1.000602=2.2758$ m.
3. Islak gecikme: $2.4135-2.2758=0.1377$ m.
4. Ortalama sıcaklık: $70.2+0.72\cdot285.15=275.5$ K.
5. $Q=10^6/\bigl(461522\cdot(3739/275.5+0.221)\bigr)=0.1571$.
6. $\text{PWV}=0.1571\cdot137.7=21.6$ mm.

Yükseklikteki 12 m unutulursa basınç 1.4 hPa fazla yüksek, sonuç da 0.5 mm fazla küçük çıkar.

### Gerçek veri

Zimmerwald üzerindeki su buharını, önceki bölümlerden bildiğimiz üç saat için hesaplıyoruz. Zenit gecikmeleri smoothing uygulanmış statik PPP'den geliyor, çünkü bir epokun smoothing uygulanmış değeri hem
öncesindeki hem sonrasındaki veriyi kullanır:

```python
from pygnsslab import io, pipeline
from pygnsslab.atmosphere import water_vapour
from pygnsslab.models.vmf3 import VMF3Grid
from pygnsslab.positioning.ppp import PPPConfig, ppp

d = "tests/data/"
cod = d + "COD0OPSFIN_20241000000_"
prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", d + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                              cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", d + "igs20_2309_satellites_sample.atx.gz")
vmf3 = VMF3Grid.read([d + "V3GR_20240409.H00_sample.gz", d + "V3GR_20240409.H06_sample.gz"], d + "orography_ell_1x1_sample.txt.gz")
obs = io.read_rinex_obs(d + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=PPPConfig(mode="static", smoothing=True), troposphere=vmf3, attitude=prod.attitude)
wv = water_vapour(sol, vmf3)
code = io.read_sinex_tro(cod + "TRO_sample.TRO.gz")                    # zenith delays of the analysis centre CODE, for comparison
print("time    ZTD [m]   ZTD of CODE   pressure [hPa]   ZHD [m]   ZWD [mm]   water [mm]   sigma")
for k in range(0, 360, 60):
    t = wv.epochs[k]
    print(f"{str(t)[11:16]}{wv.ztd[k]:10.4f}{code.ztd('ZIMM', t):12.4f}{wv.pressure[k]:14.1f}{wv.zhd[k]:13.4f}{1e3 * wv.zwd[k]:10.1f}{wv.pwv[k]:12.1f}{wv.sigma[k]:9.1f}")
own = 1e6 / (1000 * RV * (K3 / wv.tm + K2P)) * (wv.ztd - 0.0022768 * wv.pressure / (1 - 0.00266 * np.cos(2 * np.radians(wv.info["latitude"])) - 0.28e-6 * wv.info["height"]))
print("largest difference to our own formulas:", f"{1e3 * np.abs(own - wv.pwv / 1e3).max():.4f} mm;   RMS of ZTD minus CODE:",
      f"{1e3 * np.sqrt(np.mean([(wv.ztd[k] - code.ztd('ZIMM', wv.epochs[k]))**2 for k in range(0, 360, 10)])):.1f} mm")
```

```text
time    ZTD [m]   ZTD of CODE   pressure [hPa]   ZHD [m]   ZWD [mm]   water [mm]   sigma
00:00    2.1602      2.1637         907.1       2.0656      94.7        14.7      1.0
00:30    2.1693      2.1688         907.3       2.0659     103.3        16.1      1.0
01:00    2.1702      2.1738         907.5       2.0663     103.9        16.2      1.0
01:30    2.1647      2.1712         907.6       2.0667      98.0        15.3      1.0
02:00    2.1651      2.1686         907.8       2.0670      98.1        15.3      1.0
02:30    2.1669      2.1684         907.9       2.0674      99.5        15.5      1.0
largest difference to our own formulas: 0.0000 mm;   RMS of ZTD minus CODE: 3.7 mm
```

Bu nisan gecesinde, denizden 900 m yüksekteki istasyonun üzerinde yaklaşık 15 mm su var. Tropiklerde deniz düzeyinde 60 mm, kışın Arktik'te 2 mm olabilir.

### Doğruluk

pygnsslab ile 79° kuzey ile 54° güney arasındaki 20 istasyonda, iki günde ölçülen: Zenit gecikmeleri CODE'unkilerle 3.6 mm RMS düzeyinde uyuşuyor, farkların medyanı 0.1 mm. Su buharı, model yüzeyinin
yüksekliğine 100 m'den yakın istasyonlarda ERA5 hava analiziyle ([Hersbach vd., 2020][hersbach-2020]) 2.1 mm RMS düzeyinde uyuşuyor, yine sistematik bir fark olmadan. Bu farkın bir kısmı, yer tabanlı GNSS
kullanmayan ERA5'in kendi hatasıdır.

Bu karşılaştırmanın iki bulgusu genel olarak ilgi çekicidir. *Tam sayı ambiguity'ler zenit gecikmesini iyileştirmez* (3.6 yerine 3.7 mm). Zenit gecikmesi de yükseklik gibi troposfere ve alçak uydulara bağlıdır,
ambiguity'lere değil. İkinci bulgu, *barometrelerin yanılmaz olmadığıdır*: Ölçülen basınçlar hava modelininkilerden pek iyi değildi (0.6 ve 0.7 hPa RMS), iki alet ise 2 hPa'dan fazla sapıyordu. Yüksek dağlarda
ise model daha kötüdür. VMF3'ün 1° aralıklı gridi vadileri bilmez; basıncı orada 2 ila 4 hPa yanlıştı.

## 23.3 Gecikmeden elektronlara

### Fazlar ve kodlar ne söyler

İki frekanstaki ölçülerin farkında geometri yoktur ([10. bölüm](10-ionosphere.md)). Yol boyunca elektron içeriği $S$ (TECU cinsinden, m² başına $10^{16}$ elektron) ve
$q=\kappa (1/f_2^2-1/f_1^2)\times10^{16}$ ile:

```math
\begin{aligned}
P_2-P_1&=q\,S+(b_{r,2}-b_{r,1})+(b^s_2-b^s_1)+\text{gürültü},\\
L_1-L_2&=q\,S+(A_1-A_2)+\text{küçük gürültü}.
\end{aligned} \tag{23.12}
```

GPS L1 ve L2 için TECU başına $q=0.1051$ m, Galileo E1 ve E5a için 0.1288 m'dir. Bu küçüktür. Gürültüsü 0.4 m olan bir kod farkı, tek epokun elektron içeriğini ancak 4 TECU'ya kadar söyler. Gürültüsü
1 mm olan bir faz farkı değişimleri 0.01 TECU'ya kadar söyler, ama değerin kendisini söylemez.

### Düzeye oturtma

İkisini alışılmış yolla birleştiriyoruz: Biçimi faz verir, düzeyi kodun ortalaması verir ([Schaer, 1999][schaer-1999]). Bu işleme düzeye oturtma (levelling) denir. $n$ epoklu bir ark için:

```math
\hat S_k=\frac{(L_1-L_2)_k}q+\frac1n\sum_{i=1}^{n}\frac{(P_2-P_1)_i-(L_1-L_2)_i}q . \tag{23.13}
```

Bu, smoothing uygulanmış kodla (13.23) aynı fikirdir, ama kayma sorunu yoktur, çünkü ikisi de iyonosferi aynı işaretle içerir.

```python
from pygnsslab.positioning.observables import select_signals

sig = select_signals(obs, "G", require_phase=True)
f1, f2 = sig.freq[0]
q = 40.3082e16 * (1 / f2**2 - 1 / f1**2)
print(f"q = {q:.4f} m per TECU;  a bias of 1 ns = {0.299792 / q:.2f} TECU")
print("sat   noise of the code TEC   mean of code minus phase, first and second half   difference")
for sat in ("G05", "G07", "G20", "G30"):
    j = list(sig.sats).index(sat)
    code_tec, phase_tec = (sig.code[:, j, 1] - sig.code[:, j, 0]) / q, (sig.phase[:, j, 0] - sig.phase[:, j, 1]) / q
    level = code_tec - phase_tec
    level -= np.nanmean(level)
    print(f"{sat}{np.nanstd(level):15.1f} TECU{np.nanmean(level[:180]):30.2f}{np.nanmean(level[180:]):9.2f}{np.nanmean(level[:180]) - np.nanmean(level[180:]):18.2f} TECU")
```

```text
q = 0.1051 m per TECU;  a bias of 1 ns = 2.85 TECU
sat   noise of the code TEC   mean of code minus phase, first and second half   difference
G05            2.2 TECU                          0.21    -0.21              0.41 TECU
G07            3.4 TECU                          0.53    -0.53              1.07 TECU
G20            2.5 TECU                          0.26    -0.26              0.52 TECU
G30            1.6 TECU                         -0.01     0.01             -0.02 TECU
```

![Bir uyduya giden yol boyunca elektron içeriği: koddan gürültülü, fazdan düzgün ve kodun düzeyine kaydırılmış](figures/ch23-levelling.svg)

*ZIMM'in gerçek verisi, G07 uydusu. Noktalar: kod. Çizgi: ortalama fark (23.13) kadar kaydırılmış faz. Uydu batıyor, bu yüzden iyonosferdeki yol uzuyor. Değerler hâlâ uydunun ve alıcının bias'larını
içeriyor.*

Kodun gürültüsü epoktan epoka bağımsız olsaydı 180 epokun ortalaması 0.2 TECU'ya kadar iyi olurdu. Bazı arklarda iki yarının ortalamaları bundan daha çok ayrılıyor: Multipath yavaş değişir ve ortalamada yok
olmaz. Bir TECU'nun onda birkaçından birkaç TECU'ya kadar *düzeye oturtma hataları* tipiktir; [Ciraolo vd. (2007)][ciraolo-2007] 1.4 ile 5.3 TECU arası değerler buldu.

### Öteki yol: uncombined PPP

[16. bölümdeki](16-uncombined-ppp.md) filtre, her uydunun eğik gecikmesi $\tilde I$ değerini bir bilinmeyen olarak kestirir. Bu, bir bakımdan (23.13)'ten daha iyidir: Bütün uydular ve bütün ölçüler birlikte
çalışır, bir uydunun kodu ötekilerin ambiguity'lerini bulmaya yardım eder. Ambiguity'ler tam sayı olarak çözülünce uydular arasındaki *farklar* TECU'nun yüzde birkaçına kadar bilinir. Yazılım bu yöntemi
kullanır. Geriye her uydu sistemi için bir bilinmeyen kalır, (16.3)'teki $d$ bias'ı:

```math
\tilde S^s=S^s+B,\qquad B=\frac{d\,f_1^2}{\kappa\times10^{16}}=\frac{b_{r,2}-b_{r,1}}q . \tag{23.14}
```

### Bias'lar

Artık her şey $B$ değerine bağlı. *Uydu* bias'ları bilinir: Analiz merkezleri bunları yayımlar ([Dach vd., 2026][dach-2026]). *Alıcı* bias'ı ise her alıcı için belirlenmelidir. İki kod arasındaki 1 ns'lik bias
$0.2998/0.1051=2.85$ TECU eder. 10 ns ve daha büyük bias'lar olağandır; yani kalibrasyon yapılmazsa değerler onlarca TECU yanlış olur.

Bir sabit elektron içeriğinden nasıl ayrılır? Yükseklik açısıyla. Alçak bir uyduya giden yol iyonosferde daha uzundur. Düşey içerik her yerde aynı olsaydı ([Schaer, 1999][schaer-1999]):

```math
\tilde S^s=F(E^s)\,V+B . \tag{23.15}
```

Bu bir doğrudur. Eğik değerleri $F$ mapping fonksiyonuna karşı çizin. Eğim düşey elektron içeriğidir, doğrunun $F=0$ noktasındaki değeri ise bias'tır.

```python
from pygnsslab.atmosphere import total_electron_content
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

uc = ppp_uc(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, attitude=prod.attitude, troposphere=vmf3,
            config=UCPPPConfig(systems="G", mode="static", frequencies=2, iono_noise=0.05))
slant = uc.residuals["ionosphere"] * f1**2 / 40.3082e16                # TECU, with the receiver bias
el = uc.residuals["elevation"]
def F(e):
    return 1 / np.sqrt(1 - (6371 / (6371 + 506.7) * np.sin(0.9782 * (np.pi / 2 - e)))**2)      # (10.21)

for first, last, label in ((60, 120, "00:30 to 01:00"), (180, 240, "01:30 to 02:00"), (300, 360, "02:30 to 03:00")):
    s, x = slant[first:last], el[first:last]
    ok = np.isfinite(s) & (x > np.radians(20))
    (V, B), *_ = np.linalg.lstsq(np.column_stack([F(x[ok]), np.ones(ok.sum())]), s[ok], rcond=None)
    print(f"{label}: vertical {V:5.1f} TECU, bias {B:5.1f} TECU = {-B * q / 0.299792:6.2f} ns (first minus second code)")
```

```text
00:30 to 01:00: vertical  14.2 TECU, bias  31.3 TECU = -10.99 ns (first minus second code)
01:30 to 02:00: vertical  10.9 TECU, bias  35.2 TECU = -12.33 ns (first minus second code)
02:30 to 03:00: vertical  13.6 TECU, bias  31.2 TECU = -10.92 ns (first minus second code)
```

Fikir işliyor, ama bias yarım saatten yarım saate 4 TECU sıçrıyor. Bir alıcı bias'ı böyle davranmaz. "Düşey içerik her yerde aynıdır" varsayımı yanlıştır: Uydular birbirinden yüzlerce kilometre uzak yerlere
bakar ve arada gradyanlar vardır, çoğunlukla kuzey-güney doğrultusunda.

Yazılım daha iyisi için iki yol sunuyor.

**Yerel bir model.** İstasyon çevresindeki düşey içerik, pierce point'lerin (sinyalin iyonosfer tabakasını deldiği noktalar) $x$ enlem farkının ve $y$ boylam farkının bir polinomudur ([Schaer, 1999][schaer-1999]):

```math
V(x,y,t)=a_0+a_1x+a_2y+a_3x^2+a_4xy+a_5y^2 . \tag{23.16}
```

Altı katsayı zamanla değişir: Değerleri her 30 dakikada bir düğüm noktalarında verilir, aralarında doğrusal enterpolasyon yapılır. Zayıf koşullar, verinin bir şey söylemediği yerlerde komşu düğümleri birbirine
benzer tutar. Bunlara ek olarak her uydu sistemi için bütün gün boyunca sabit tek bir bias vardır. Bias sabittir, iyonosfer değildir; geometri değişirken toplanan bir günlük veri ikisini ayırır. 20°'nin
altındaki ölçüler kullanılmaz, çünkü mapping fonksiyonu orada güvenilir değildir. Bu yöntem dışarıdan hiçbir şey istemez.

**Global bir harita.** Harita her pierce point'te $V$ değerini verir ([Hernández-Pajares vd., 2009][hernandez-pajares-2009]). O zaman $B$, $\tilde S^s-F(E^s) V_{\text{map}}$ değerlerinin bütün uydular ve epoklar üzerinden
medyanıdır. Bu basit ve sağlamdır, sonucu da haritanın düzeyine bağlar.

```python
gim = io.read_ionex(cod + "GIM_sample.INX.gz")
for calibration, name in ((gim, "global map"), ("local", "local model")):
    tec = total_electron_content(uc, calibration)
    v = tec.vertical[np.isfinite(tec.vertical)]
    print(f"{name:12s} bias {tec.bias['G']:5.1f} TECU = {tec.info['bias_ns']['G']:6.2f} ns;  above the station {tec.vtec[0]:4.1f} TECU at 0 h, {tec.vtec[-1]:4.1f} at 3 h;"
          f"  all vertical values {v.min():.1f} to {v.max():.1f}")
print(f"bias of this receiver according to CODE (other code signal): {gim.receiver_bias[('G', 'ZIMM')]:.2f} ns")
```

```text
global map   bias  32.2 TECU = -11.30 ns;  above the station 14.1 TECU at 0 h, 13.1 at 3 h;  all vertical values 10.4 to 15.4
local model  bias  34.5 TECU = -12.11 ns;  above the station 12.1 TECU at 0 h, 10.6 at 3 h;  all vertical values 9.2 to 13.7
bias of this receiver according to CODE (other code signal): -11.15 ns
```

![Yarım saat boyunca bütün uyduların eğik elektron içeriği mapping fonksiyonuna karşı, içlerinden geçen bir doğruyla](figures/ch23-calibration.svg)

*20°'nin üzerindeki bütün uyduların 01:30 ile 02:00 arasında kestirilen eğik değerleri, mapping fonksiyonuna karşı. İyonosfer her yerde aynı olsaydı bütün noktalar tek bir doğru üzerinde olurdu. Doğru ekseni sıfırın çok
üzerinde kesiyor: Bu, alıcının bias'ıdır. Doğrunun çevresindeki saçılma gürültü değildir. İyonosferin yerden yere değişmesidir.*

İki kalibrasyon arasında yaklaşık 2 TECU fark var. Gecenin üç saati yerel model için azdır. Yazılım, tam günlerle, CODE'un aynı alıcılar için belirlediği alıcı bias'larıyla ([Dach vd., 2026][dach-2026]) iki günde 12
istasyonda karşılaştırıldı: Haritayla farkın saçılması GPS için 0.15 ile 0.20 ns arası (0.5 TECU), Galileo için 0.09 ile 0.11 ns arası (0.25 TECU). Yerel modelle yaklaşık 1 ns (2.5 TECU). (CODE bias'ları haritayla birlikte
bulur. Yani ilk karşılaştırma haritanın değil, eğik gecikmelerin doğru olduğunu gösterir.) Yerel modelden gelen düşey içerik haritadan, 30°'nin üzerindeki enlemlerde 1.6 TECU RMS, ekvator yakınında ise 4.3 TECU RMS
ayrılır; orada iyonosfer, tek bir istasyon çevresindeki bir polinom için fazla düzensizdir.

### Negatif elektronlar

Bazen bir düşey TEC listesinde sıfırın altında sayılar bulunur. Negatif elektron yoktur. Negatif bir değer her zaman yanlış bir bias'ın belirtisidir. Bias $\delta B$ kadar yanlışsa düşey değer şu kadar yanlıştır:

```math
\delta V=-\frac{\delta B}{F(E)} . \tag{23.17}
```

Hata, $F=1$ olan zenitte en büyüktür, 20°'de bunun yarısı kadardır. Bu yüzden iki şey görülür: gerçek içeriğin yalnızca birkaç TECU olduğu gecelerde sıfırın altında değerler ve uyduların bir yelpaze gibi açılan eğrileri;
yüksek uydular alçaklardan daha çok sapar. Bias doğruysa bütün uyduların düşey değerleri, pierce point'leri birbirine yakın olduğunda uyuşur. Bu, yalnızca gözle bile yapılabilen iyi bir kalibrasyon testidir.

### Hangi elektronlar?

Yöntem uydu ile alıcı arasındaki bütün elektronları sayar, asıl iyonosferin üzerinde, 20 000 km'ye kadar uzanan *plazmasferdekileri* de. Bunlar birkaç TECU'dur ve geceleri toplamın büyük bir kısmını
oluşturur. İyonosondalar ve alçak yörüngedeki uydular bunları görmez. GNSS değerleri başkalarıyla karşılaştırılırken bu akılda tutulmalıdır. 450 km'deki ince tabaka modeli de ek bir yaklaşıklıktır. 20° yükseklik açısının
altında hatası hızla büyür.

## 23.4 Hareketlilik: ROTI

### Tanım ve gürültü

Bazen önemli olan elektronların miktarı değil, yerden yere ve zaman içindeki değişimidir. Bunun için yalnızca fazlar gerekir, kalibrasyon gerekmez. [10. bölüm](10-ionosphere.md) TEC değişim hızını (rate of TEC, ROT) (10.26) ile, bunun
beş dakikalık pencerelerdeki standart sapması olan ROTI'yi (*rate of TEC index*) (10.27) ile tanımlamıştı ([Pi vd., 1997][pi-1997]).

Fazın gürültüsü buna ne katar? $L_1-L_2$ gürültüsü $\sqrt2 \sigma_L$, iki epokun farkınınki $2\sigma_L$ olur. Epoklar arasında 30 s, yani yarım dakika varsa:

```math
\sigma_{\text{ROT}}=\frac{2\,\sigma_L}{q\,\Delta t}=\frac{2\cdot0.7\ \text{mm}}{0.105\ \text{m/TECU}\cdot0.5\ \text{dk}}=0.027\ \text{TECU/dk} . \tag{23.18}
```

Taban değer budur: Sakin veri dakikada 0.02 ile 0.05 TECU arası verir. Düzensizlikler için yaygın eşik 0.5'tir, yani bunun çok üzerindedir. Örneğin [Ma ve Maruyama (2006)][ma-maruyama-2006], Japonya üzerindeki
bir plazma kabarcığının son kalıntılarını 0.5 ile 1 arasındaki değerlere kadar izler.

Yükselen bir uydunun değişimi gibi düzgün bir değişim sayılmaz, çünkü standart sapma pencerenin ortalamasına göre alınır.

### Kılık değiştirmiş cycle slip'ler

*Tek* frekanstaki bir çevrimlik slip $L_1-L_2$ farkını 19 ya da 24 cm, yani 1.8 ya da 2.3 TECU değiştirir. 30 s içinde bu, tek bir değerde dakikada 3.6 ya da 4.6 TECU'luk bir ROT demektir. Geri kalanları birbirine eşit $n$ değer
arasındaki $a$ büyüklüğünde bir outlier (kaba hatalı ölçü), $a\sqrt{\tfrac1n(1-\tfrac1n)}$ standart sapmasını verir; bir penceredeki on değer için bu $0.3 a$, burada dakikada 1.1 ya da 1.4 TECU olur. Sakin bir iyonosferde böyle bir atlama hemen göze
çarpar. Bozulmuş bir iyonosferde ise gerçek değişimler de aynı büyüklüğe ulaşır ve dar bir sınır tam da ölçmek istediğimiz şeyi atardı. Yazılım yalnızca dakikada 10 TECU'nun üzerindeki değişimleri slip sayar; bu yüzden alıcının
işaretlemediği tek çevrimlik bir slip, bir uydudaki güçlü bir bozulma gibi görünür.

İki frekansta *aynı* sayıda çevrimlik slip daha da zordur. İkisinde birer çevrim, farkı $\lambda_2-\lambda_1=5.4$ cm $=0.51$ TECU değiştirir; bu, dakikada 1.03 TECU'luk bir ROT ve $0.3\cdot1.03=0.31$ ROTI eder. Orta
düzeyde bir bozulma gibi görünür. Alıcı slip'i işaretlemezse, yalnızca bu veriyle kimse onu iyonosferden ayıramaz. Bu yüzden tek bir uydunun tek bir penceredeki yüksek değerine kuşkuyla bakmak gerekir.

```python
rng = np.random.default_rng(11)
minutes = np.arange(0, 180.01, 0.5)
quiet = 20 + 5 * np.sin(2 * np.pi * minutes / 360)                     # smooth slant TEC during three hours
storm = quiet + np.cumsum(np.where((minutes > 60) & (minutes <= 120), 0.3 * rng.standard_normal(minutes.size), 0.0))   # irregular steps
slip = quiet + (minutes >= 90) * (299792458 / f2 - 299792458 / f1) / q
slip1 = quiet + (minutes >= 90) * 299792458 / f1 / q
def roti_of(tec):
    observed = tec + np.sqrt(2) * 0.0007 / q * rng.standard_normal(tec.size)        # phase noise 0.7 mm
    rot = np.diff(observed) / 0.5
    return np.array([np.std(rot[i:i + 10]) for i in range(0, rot.size, 10)])
for name, series in (("quiet", quiet), ("disturbed from 60 to 120 min", storm), ("one cycle on both frequencies", slip), ("one cycle on L1 only", slip1)):
    r = roti_of(series)
    print(f"{name:32s} ROTI: median {np.median(r):.3f}, largest {r.max():.2f}, windows above 0.5: {np.sum(r > 0.5)} of {r.size}")
```

```text
quiet                            ROTI: median 0.027, largest 0.04, windows above 0.5: 0 of 36
disturbed from 60 to 120 min     ROTI: median 0.032, largest 0.67, windows above 0.5: 7 of 36
one cycle on both frequencies    ROTI: median 0.026, largest 0.32, windows above 0.5: 0 of 36
one cycle on L1 only             ROTI: median 0.024, largest 1.10, windows above 0.5: 1 of 36
```

![İkinci saatinde düzensizlikler bulunan simüle edilmiş elektron içeriği, değişim hızı ve ROTI](figures/ch23-roti.svg)

*Simülasyon. Üstte: eğik elektron içeriği. Ortada: dakikadaki değişimi. Altta: ROTI, yani beş dakikalık pencerelerdeki standart sapma, 0.5 eşiğiyle birlikte.*

Aynısını ZIMM'in gerçek verisiyle, yazılımın fonksiyonunu kullanarak yapıyoruz. Fonksiyon 30°'nin üzerindeki uyduları kullanır ve uydu konumlarına yalnızca bu sınır için ihtiyaç duyar:

```python
from pygnsslab.atmosphere import roti
from pygnsslab.orbits.broadcast import BroadcastEphemeris

result = roti(obs, BroadcastEphemeris(io.read_rinex_nav(d + "brdc1000.24n.gz")), systems="G")
print(result.summary())
```

```text
ROTI ZIMM: median 0.025 TECU/min, 0.0 % of 212 values above 0.5 (irregularities)
  most disturbed: 2024-04-09 00:32:30, mean of the satellites 0.04 TECU/min
```

Orta Avrupa'da sakin bir gece: Değer, gürültünün değeridir.

### Ekvatorda gün batımından sonra

En güçlü düzensizlikler, manyetik ekvatorun yakınında, gün batımını izleyen saatlerde oluşur. Güneş batınca alt iyonosferdeki iyonlar dakikalar içinde elektronlarla yeniden birleşir; üst kısım ise varlığını korur ve elektrik alanlarıyla
yukarı kaldırılır. O zaman yoğun plazma seyrek plazmanın üzerinde durur, sanki su yağın üzerinde duruyormuş gibi. Böyle bir katmanlaşma kararsızdır. Seyrek plazma kabarcıkları yukarı doğru yarıp geçer, 1000 km'nin üzerine
yükselir ve içlerinde yoğunluk, metrelere varıncaya dek her ölçekte değişir. Tek tek uydulara doğru TEC dakikalar içinde onlarca TECU düşer. Sinyallerin gücü ve fazı dalgalanır (*sintilasyon*), alıcılar kilidi yitirir
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 39. bölüm).

pygnsslab ile, manyetik ekvatora yakın Libreville'de Ekim 2026'nın bir gününde ölçülen: ROTI, saat 19 ile 21 arasında dakikada 0.03 TECU'dan 1 TECU'nun üzerine çıktı. Bozulmaların görüldüğü ikinci bölge, manyetik fırtınalar
sırasında kutup ışığı (aurora) kuşağıdır ([Pi vd., 1997][pi-1997]).

**Bunun konum belirleme için anlamı.** Ionosphere-free kombinasyon gecikmeyi yine giderir, ama iki fazın farkıyla cycle slip yakalamak güvenilmez olur (14.12 kısmı daha iyi bir yol gösterir), arklar kısalır ve iyonosferi fazla katı tutan bir filtre başarısız olur
([16. bölüm](16-uncombined-ppp.md)). pygnsslab ile yapılan, sıfırdan başlayan bir saatlik oturumlar o saatin ROTI değerine göre ayrıldığında, sakin oturumların %90'ında ambiguity'ler 16.5 dakika sonra, bozulmuş olanların
%90'ında 26.5 dakika sonra çözülmüştü (ionosphere-free hesap motoru, 184 sakin ve 8 bozulmuş oturum; yani bu yalnızca bir eğilim gösterir). Bu yüzden ROTI her konum belirleme kampanyasının yararlı bir yoldaşıdır: Suçun
iyonosferde mi alıcıda mı olduğunu söyler.

## 23.5 Sık yapılan hatalar

* **Deniz düzeyindeki basınç.** Meteoroloji servisleri basıncı deniz düzeyine indirgenmiş olarak bildirir. 500 m'de fark yaklaşık 60 hPa, yani 20 mm sudur. Formül *antendeki* basıncı ister.
* **Ampirik bir modelin basıncı.** Hataları birkaç milimetreyi bulan ve hava olayı gibi görünen bir su buharı verir.
* Aynı hesap zincirinde farklı yazarların **sabitlerini karıştırmak**.
* **Su buharını filtrenin kestirdiği ıslak gecikmeden okumak.** O değer, başta verilen (a priori) hidrostatik gecikmenin hatasını içerir. Toplamı alın ve yeniden ayırın.
* Kalibrasyon yapmadan **uncombined PPP'nin eğik gecikmelerini TEC sanmak** ya da PPP'de bir haritayı koşul olarak kullanıp sonra sonuçla haritayı "doğrulamak".
* **Bir bias'ın hangi kodlara ait olduğunu unutmak.** `C1C - C2W` bias'ı `C1W - C2W` bias'ından farklıdır, bazı alıcılarda 1 ns, yani 3 TECU.
* **Farklı örnekleme aralıklarının ROTI değerlerini karşılaştırmak.** Gürültü ve düzensizliklerin ölçeği aralığa bağlıdır. Tanım 30 s ister ya da neyin kullanıldığı belirtilmelidir.

## Özet

* Su buharı: $\text{PWV}=Q (\text{ZTD}-\text{ZHD})$, $Q=10^6/[\rho_wR_v(k_3/T_m+k_2')]\approx0.156$. Hidrostatik gecikme antendeki basınçtan bulunur, hPa başına 2.28 mm.
* 1 hPa basınç hatası 0.36 mm su, $T_m$ değerindeki 5 K %1.8, zenit gecikmesindeki 6 mm ise 0.9 mm verir. Doğruluk yaklaşık 1 ile 2 mm arasındadır.
* Bir hesap zincirindeki bütün sabitler birbirine ait olmalıdır: $k_1$ sabitindeki %0.11, 0.4 mm su eder.
* Elektron içeriği: TECU başına L1 ile L2 arasında 0.105 m. Biçimi fazlar, düzeyi kodlar ya da tam sayılar verir.
* Birkaç on TECU olan alıcı bias'ı, yükseklik açısına bağlılık yoluyla, $\tilde S=F(E)V+B$, yerel bir modelle ya da bir haritayla ayrılır. Negatif değerler yanlış bir bias'ı gösterir.
* ROTI: TEC değişim hızının beş dakikadaki standart sapması; 0.05'in altı sakin, 0.5 TECU/dk üzeri düzensizlik. Kalibrasyon gerektirmez.

## Alıştırmalar

**23.1** ZTD = 2.2010 m, yükseklik 980 m, enlem 46.9°, antendeki basınç 905.3 hPa, $T_m=272$ K. Islak gecikmeyi ve su buharını hesaplayın.

**23.2** Bir istasyonun barometresi 2 hPa fazla gösteriyor. Su buharındaki hata ne kadardır ve işareti nedir?

**23.3** $k_2'$ ihmal edilirse $Q\approx T_m/1726$ olduğunu (23.6) ile gösterin. Bu yaklaşımın hatası ne kadardır?

**23.4** Bir alıcıda Galileo'nun C1C ve C5Q kodları var (E1 ve E5a). Aralarındaki bias 12 ns. Bu kaç TECU eder? E1'deki eğik gecikmeler kaç metre kayar?

**23.5** Aynı anda 80° ve 25°'de iki uydu gözleniyor. Kalibre edilmemiş eğik değerler 41.0 ve 55.0 TECU. (10.21) mapping fonksiyonunu kullanarak düşey içeriği ve bias'ı (23.15) ile hesaplayın. Alçak uydunun pierce point'indeki
düşey içerik ötekindekinden 3 TECU yüksekse ikisi de ne kadar değişir?

**23.6** L1'de iki ve L2'de iki çevrimlik bir slip, 30 s aralıkta hangi ROTI değerine yol açar? Peki 60 s aralıkta ve pencere başına beş değerle bir çevrimlik slip?

**23.7** (Bilgisayar) Kalibrasyonu simüle edin: düşey içerik $20-0.5 x$ TECU ($x$: pierce point'in derece cinsinden enlem farkı), 47° kuzeydeki bir istasyon için 24 saat boyunca [16. bölümdeki](16-uncombined-ppp.md) uydular, 30 TECU
bias. $V$ ve $B$ değerlerini (23.15) ile önce bütün gün için birer kez, sonra enlem yönünde ek bir gradyanla kestirin. İki durumda bias'ın hatası ne kadardır?

**23.8** Bir fırtına cephesi bir saat içinde 12 mm ek su buharı getiriyor. Zenit gecikmesi ne kadar değişir? Bunu [15. bölümdeki](15-precise-point-positioning.md) filtrenin süreç gürültüsüyle karşılaştırın. Ayarlarda neyi değiştirirdiniz?

## Nerede kullanılıyor

* `pygnsslab.atmosphere.water_vapour`: `conversion_factor` (23.6), `mean_temperature` (23.9), `water_vapour`; sabitlerin oranı `_VMF3_ZHD_SCALE` adıyla bulunur.
* `pygnsslab.atmosphere.ionosphere`: `roti`, `calibration="local"` ile ya da bir haritayla `total_electron_content`, `slant_factor` (10.21).
* `pygnsslab.pipeline`: `water_vapour_auto`, `ionosphere_auto`; komut satırında `pwv`, `tec`, `roti`.

Yazılımdaki basitleştirmeler: Her gün için ayrı bir PPP yapılır, bu yüzden ilk ve son dakikaların zenit gecikmesi daha belirsizdir. Elektron içeriği ince bir tabakanınkidir. Yalnızca birinci dereceden iyonosfer gecikmesi göz önüne alınır.
Haritayla kalibrasyonda her uydu sistemi günde bir sabit bias alır.

## Okuma önerileri

* [Bevis vd. (1992)][bevis-1992]: GPS meteorolojisini kuran makale; ortalama sıcaklık.
* [Bevis vd. (1994)][bevis-1994]: dönüşüm çarpanı ve belirsizliği, burada kullanılan kırılma (refractivity) sabitleriyle birlikte.
* [Rüeger (2002)][rueger-2002]: kırılma sabitleri.
* [Saastamoinen (1972)][saastamoinen-1972] ve [Davis vd. (1985)][davis-1985]: hidrostatik gecikme.
* [Hersbach vd. (2020)][hersbach-2020]: ERA5 hava analizi.
* [Schaer (1999)][schaer-1999]: GPS'ten elektron içeriği, mapping fonksiyonları ve global haritalar.
* [Hernández-Pajares vd. (2009)][hernandez-pajares-2009]: IGS'nin haritaları ve doğrulanmaları.
* [Pi vd. (1997)][pi-1997]: ROT ve ROTI.

[askne-nordius-1987]: appendix-e-bibliography.md#askne-nordius-1987
[bevis-1992]: appendix-e-bibliography.md#bevis-1992
[bevis-1994]: appendix-e-bibliography.md#bevis-1994
[ciraolo-2007]: appendix-e-bibliography.md#ciraolo-2007
[dach-2026]: appendix-e-bibliography.md#dach-2026
[davis-1985]: appendix-e-bibliography.md#davis-1985
[hernandez-pajares-2009]: appendix-e-bibliography.md#hernandez-pajares-2009
[hersbach-2020]: appendix-e-bibliography.md#hersbach-2020
[landskron-bohm-2018a]: appendix-e-bibliography.md#landskron-bohm-2018a
[ma-maruyama-2006]: appendix-e-bibliography.md#ma-maruyama-2006
[pi-1997]: appendix-e-bibliography.md#pi-1997
[rueger-2002]: appendix-e-bibliography.md#rueger-2002
[saastamoinen-1972]: appendix-e-bibliography.md#saastamoinen-1972
[schaer-1999]: appendix-e-bibliography.md#schaer-1999
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[thayer-1974]: appendix-e-bibliography.md#thayer-1974
