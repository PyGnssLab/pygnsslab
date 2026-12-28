# 6. Sinyaller ve ölçüler

20 000 km uzaktaki bir uydu, sinyallerinin her birini birkaç on wattla gönderir; bu, bir otomobil farının gücü kadardır (hepsi birlikte, uydunun
tipine göre 20 ile 265 W arası; [Steigenberger vd., 2018][steigenberger-2018]). Kibrit kutusundan büyük olmayan bir alıcı ise bu uyduya olan
uzaklığı birkaç desimetre, uzaklıktaki değişimi birkaç milimetre hatayla ölçer. Bu bölüm bunun nasıl mümkün olduğunu açıklar: radyo dalgası nedir,
hangi uydular hangi frekanslarda yayın yapar, dalgaların üzerinde ne yazılıdır, alıcı sinyali gürültünün içinde nasıl bulur ve sonunda bir dosyaya ne
yazar. Bölüm, [1. bölüme](01-the-idea.md) (uzaklıklardan konum belirleme) ve [2. bölüme](02-time.md) (saatler ve zaman ölçekleri) dayanır. Sonunda bir
ölçü dosyasını okuyabilecek ve içindeki her sayının ne olduğunu söyleyebileceksiniz.

## 6.1 Dalgalar: frekans, dalga boyu, faz

Durgun suya bir taş atın. Su üzerindeki bir mantar hep aynı yerde iner çıkar, dalga tepelerinin oluşturduğu desen ise dışarı doğru ilerler. Radyo
dalgası da böyle davranır; yalnız burada maddesel hiçbir şey hareket etmez: elektrik ve manyetik alan salınır, desen de ışık hızıyla ilerler.

Sabit bir noktada basit bir dalganın alanı şöyledir:

```math
s(t) = A\cos\big(2\pi f t + \varphi_0\big).
\tag{6.1}
```

Burada $A$ **genlik** (amplitude), $f$ ise **frekans**, yani saniyedeki salınım sayısıdır; hertz (Hz) ile ölçülür. Parantez içindeki açıya **faz**
denir. Faz her salınımda $2\pi$ kadar büyür. Uydularla konum belirlemede fazı **çevrim** (cycle) ile saymayı yeğleriz: bir çevrim tam bir salınımdır,
yani $2\pi$ rad ya da 360°. Bunu şöyle yazarız:

```math
\phi(t) = f\, t + \phi_0 \quad\text{[çevrim]}, \qquad s(t) = A\cos 2\pi\phi(t).
\tag{6.2}
```

Frekans, fazın değişim hızıdır: $f = d\phi/dt$. Bu kısa cümle, bölümün büyük bir kısmını taşır.

Şimdi dalga yol alsın. Vericiden $x$ uzaklığında, $t$ anında gördüğümüz şey vericiden $t - x/c$ anında çıkmıştır; boşlukta $c$ = 299 792 458 m/s'dir.
Demek ki $x$ uzaklığındaki faz şöyledir:

```math
\phi(x,t) = f\Big(t - \frac{x}{c}\Big) + \phi_0 = f t - \frac{x}{\lambda} + \phi_0,
\qquad \lambda = \frac{c}{f}.
\tag{6.3}
```

Buradaki $\lambda$ **dalga boyu**, yani belirli bir anda iki dalga tepesi arasındaki uzaklıktır. En iyi bilinen GPS sinyali için, $f$ = 1575.42 MHz
ile, şu değeri buluruz:

```math
\lambda = \frac{299\,792\,458\ \text{m/s}}{1\,575\,420\,000\ \text{1/s}} = 0.1903\ \text{m}.
```

(6.3) denklemi, hassas konum belirlemenin temel düşüncesini zaten içerir. Uydu ile alıcı arasında $x/\lambda$ çevrim, yani yaklaşık 110 milyon çevrim
vardır. Uzaklık bir dalga boyu, 19 cm artarsa alınan faz bir çevrim geri kalır. Bir alıcı iki fazı, bir çevrimin yaklaşık yüzde biri hassasiyetle
karşılaştırabilir. Bu da 2 mm demektir. Dalga, çok ince bölmeli bir cetveldir. Tek sorun, bütün bölme çizgilerinin birbirinin aynısı olmasıdır. Buna
6.9 kısmında döneceğiz.

**Neden bu frekanslar?** Bütün navigasyon uyduları 1.1 ile 1.7 GHz arasında (*L bandı*), birkaçı ayrıca 2.5 GHz'te yayın yapar. Bu bir uzlaşmadır:

* Yaklaşık 1 GHz'in altında iyonosfer sinyali çok geciktirir. Gecikme $1/f^2$ ile orantılıdır ([10. bölüm](10-ionosphere.md)): 150 MHz'te,
  1.5 GHz'tekinin yüz katı olurdu.
* Yaklaşık 5 GHz'in üstünde yağmur ve bulutlar sinyali zayıflatır. Ayrıca her yönden aynı anda sinyal alan bir anten daha az güç toplar, çünkü etkin
  alanı $\lambda^2$ ile orantılıdır.
* 1.5 GHz'te alıcı anteni yaklaşık bir el büyüklüğündedir; ağaç yaprakları ve ince bulutlar pek etkili olmaz. Duvarlar ve toprak ise sinyali yine de
  durdurur.

Dalgalar *dairesel polarizedir*: elektrik alanının yönü, çevrim başına bir kez olmak üzere, tirbuşon gibi döner. Bu sayede alıcıyı uyduya göre
yöneltmek gerekmez. Bunun bedeli wind-up denen küçük bir etkidir; onu [11. bölüm](11-antennas.md) ele alır.

## 6.2 Uydu sistemleri

Dört sistem bütün Dünya'yı, ötekiler bir bölgeyi kapsar ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 7 ile 12 arasındaki bölümler).
Hepsi aynı ilkeyle çalışır ve birbirine çok benzeyen sinyaller kullanır; bu sayede tek bir alıcı hepsini birlikte kullanabilir. Hepsine birden
**GNSS** (global navigation satellite systems) denir. Ölçü dosyaları her sistemi bir harfle gösterir.

| sistem | harf | işleten | yörüngeler (nominal) | büyük yarı eksen | eğim | çoklu erişim |
|---|---|---|---|---|---|---|
| GPS | G | ABD | 6 düzlemde 24 ile 32 arası uydu | 26 560 km | 55° | CDMA |
| GLONASS | R | Rusya | 3 düzlemde 24 | 25 510 km | 64.8° | FDMA, yeni sinyaller CDMA |
| Galileo | E | Avrupa Birliği | 3 düzlemde 24 ve yedekler | 29 600 km | 56° | CDMA |
| BeiDou (BDS-3) | C | Çin | 3 düzlemde 24 | 27 910 km | 55° | CDMA |
| BeiDou | C | Çin | birkaç eğik yer eşzamanlı (IGSO) ve yer sabit (GEO) uydu | 42 160 km | 55° ve 0° dolayı | CDMA |
| QZSS | J | Japonya | hafif eliptik yörüngelerde birkaç IGSO, ayrıca GEO | 42 160 km | yaklaşık 40° ve 0° dolayı | CDMA |
| NavIC | I | Hindistan | birkaç IGSO ve GEO | 42 160 km | 29° ve 0° dolayı | CDMA |
| SBAS | S | çeşitli bölgeler | GEO | 42 160 km | 0° dolayı | CDMA |

Tabloda birkaç yeni sözcük var:

* **MEO** (medium Earth orbit, orta yükseklikte yörünge): ilk dört satırdaki uydular; yerden 19 000 ile 23 000 km arası yüksektedirler. Dünya'nın
  çevresini 11 ile 14 saat arası bir sürede dolanırlar.
* **GEO**: ekvatorun üzerinde, periyodu bir yıldız günü olan dairesel yörünge. Dünya'dan bakınca uydu yerinde durur.
* **IGSO**: aynı periyot, ama eğik yörünge. Dünya'dan bakınca uydu, hep aynı boylamda kalarak ekvatorun kuzeyine ve güneyine uzanan bir sekiz çizer.
  Bu izleri [7. bölüm](07-orbits.md) hesaplar.
* **SBAS** (satellite-based augmentation systems, uydu tabanlı destek sistemleri): havacılık için GPS düzeltmeleri ve GPS'te bir sorun olduğunda uyarı
  gönderen yer sabit uydular. Sinyalleri uzaklık ölçmek için de kullanılabilir.
* **CDMA** ve **FDMA**, radyo spektrumunu paylaşmanın iki yoludur, 6.6 kısmına bakın.

Açık bir yerden her an tek bir küresel sistemin 8 ile 12 arası, bütün sistemlerin toplam 30 ile 45 arası uydusunu görürüz. Her uydunun bir numarası
vardır. Ölçü dosyalarında önce sistemin harfi gelir: `G05` 5 numaralı GPS uydusu, `E11` bir Galileo uydusu, `R07` bir GLONASS uydusudur. GPS'te bu
numara uydunun kendisine değil, gönderdiği *koda* aittir (PRN, 6.4 kısmı). Bir uydu değiştirildiğinde yerine gelen uydu aynı numarayı alabilir.
Belirli bir uydunun bir özelliği, örneğin anteninin yeri gerektiği anda bu önem kazanır.

## 6.3 Frekanslar

Bir uydunun bütün sinyalleri tek bir atom saatinden türetilir. GPS'in saati $f_0$ = 10.23 MHz temel frekansında çalışır ve taşıyıcı frekanslar bunun
katlarıdır ([IS-GPS-200][is-gps-200]; [IS-GPS-705][is-gps-705]): L1 $154 f_0$, L2 $120 f_0$, L5 ise $115 f_0$ değerindedir. Öteki sistemler de aynı
$f_0$ frekansının basit katlarını kullanır; yalnızca klasik GLONASS sinyalleri buna uymaz (6.6 kısmı). Birkaç sistem bilerek GPS ile tamamen aynı
frekansları kullanır; böylece alıcı yapmak ve sistemleri birleştirmek kolaylaşır.

Tablo, sinyalleri açık olan veya yaygın kullanılan bantları gösterir ([Gini ve Hauschild, 2024][gini-hauschild-2024], 5.2.17 kısmı). *Bant rakamı*,
ölçü dosyalarının kullandığı numaradır (6.10 kısmı).

| sistem | bant rakamı | adı | frekans [MHz] | dalga boyu [m] |
|---|---|---|---|---|
| GPS, QZSS | 1 | L1 | 1575.42 | 0.1903 |
| | 2 | L2 | 1227.60 | 0.2442 |
| | 5 | L5 | 1176.45 | 0.2548 |
| GLONASS | 1 | G1 | $1602 + 0.5625k$ | 0.187 |
| | 2 | G2 | $1246 + 0.4375k$ | 0.241 |
| | 4, 6, 3 | G1a, G2a, G3 (CDMA) | 1600.995, 1248.06, 1202.025 | 0.1873, 0.2402, 0.2494 |
| Galileo | 1 | E1 | 1575.42 | 0.1903 |
| | 5 | E5a | 1176.45 | 0.2548 |
| | 7 | E5b | 1207.14 | 0.2483 |
| | 8 | E5 (a ve b birlikte) | 1191.795 | 0.2515 |
| | 6 | E6 | 1278.75 | 0.2344 |
| BeiDou | 2 | B1I | 1561.098 | 0.1920 |
| | 1 | B1C | 1575.42 | 0.1903 |
| | 5 | B2a | 1176.45 | 0.2548 |
| | 7 | B2I, B2b | 1207.14 | 0.2483 |
| | 8 | B2 (a ve b birlikte) | 1191.795 | 0.2515 |
| | 6 | B3I | 1268.52 | 0.2363 |
| QZSS | 6 | L6 | 1278.75 | 0.2344 |
| NavIC | 5, 9, 1 | L5, S, L1 | 1176.45, 2492.028, 1575.42 | 0.2548, 0.1203, 0.1903 |
| SBAS | 1, 5 | L1, L5 | 1575.42, 1176.45 | 0.1903, 0.2548 |

![Sistemlerin 1160 ile 1620 MHz arasındaki taşıyıcı frekansları](figures/ch06-frequencies.svg)

*Küresel sistemlerin taşıyıcıları. İki grup görülüyor: 1176 ile 1279 MHz arasındaki alt L bandı ve 1561 ile 1605 MHz arasındaki üst L bandı. Sistemler
1176.45, 1207.14 ve 1575.42 MHz frekanslarını paylaşır. GLONASS için 14 kanalın kapladığı aralık çizilmiştir.*

Her uydu neden iki veya daha çok frekansta yayın yapar? İyonosfer bunları farklı miktarda geciktirir. İki frekanstan gecikmeyi hesaplayıp ortadan
kaldırabiliriz ([8. bölüm](08-observation-equations.md)). En önemli neden budur.

Tabloyu denetleyelim: frekanslar $f_0$ frekansının katları mı, bir programın kullandığı frekanslarla uyuşuyorlar mı?

```python
import numpy as np

c = 299792458.0                                   # speed of light [m/s]
f0 = 10.23e6                                      # fundamental frequency [Hz]
multiple = {"L1/E1/B1C": 154, "B1I": 152.6, "E6/L6": 125, "B3I": 124, "L2": 120, "E5b/B2b": 118, "E5": 116.5,
            "L5/E5a/B2a": 115, "S": 243.6}
print("band         f [MHz]   wavelength [m]")
for name, m in multiple.items():
    print(f"{name:11s} {m * f0 / 1e6:9.3f} {c / (m * f0):10.4f}")
k = np.arange(-7, 7)                              # GLONASS channels
g1, g2 = 1602e6 + k * 562.5e3, 1246e6 + k * 437.5e3
print(f"GLONASS G1 {g1[0] / 1e6} ... {g1[-1] / 1e6} MHz, 7 G1/G2 = {(7 * g1 / g2).min():.6f} ... {(7 * g1 / g2).max():.6f}")

from pygnsslab.gnss import FREQUENCIES
own = {round(m * f0) for m in multiple.values()}
used = {round(f) for s in "GECJIS" for f in FREQUENCIES[s].values()}
print("same frequencies as pygnsslab.gnss:", own == used)
```

```text
band         f [MHz]   wavelength [m]
L1/E1/B1C    1575.420     0.1903
B1I          1561.098     0.1920
E6/L6        1278.750     0.2344
B3I          1268.520     0.2363
L2           1227.600     0.2442
E5b/B2b      1207.140     0.2483
E5           1191.795     0.2515
L5/E5a/B2a   1176.450     0.2548
S            2492.028     0.1203
GLONASS G1 1598.0625 ... 1605.375 MHz, 7 G1/G2 = 9.000000 ... 9.000000
same frequencies as pygnsslab.gnss: True
```

İki GLONASS frekansının oranı her kanalda 9 : 7'dir. İki frekans birleştirilirken bu önemlidir.

## 6.4 Dalganın üzerinde ne var: taşıyıcı, kod, mesaj

Yalın bir dalga (6.1) bilgi taşımaz. Fazını ölçebilirdik, ama gördüğümüz tepenin bunca tepeden hangisi olduğunu, hangi uydudan geldiğini ve ne zaman
gönderildiğini bilemezdik. Bu yüzden uydu dalgayı *modüle eder*: üzerine bir desen yazar.

Bir GNSS sinyalinin üç katmanı vardır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 4. bölüm):

1. **Taşıyıcı** (carrier) dalganın kendisidir; frekansı yukarıdaki tablodaki frekanstır.
2. **Kod** (code), $+1$ ve $-1$ sayılarından oluşan, rastgele görünen ama bilinen sabit bir dizidir. Her sayıya **chip** denir (bit denmez, çünkü
   bilgi taşımaz). Her uydunun kendi dizisi vardır; buna *pseudo-random noise* kodu veya kısaca **PRN** kodu denir.
3. **Navigasyon mesajı** veri bitlerinden oluşur; bu veriler arasında uydunun yörüngesi ve saat hatası da vardır.

Üçü birbiriyle çarpılır:

```math
s(t) = \sqrt{2C}\; m(t)\; x(t)\; \cos\big(2\pi f t + \varphi_0\big), \qquad m(t),\, x(t) \in \{+1, -1\},
\tag{6.4}
```

burada $C$ sinyalin gücü, $x(t)$ kod, $m(t)$ ise mesaj, yani veri bitleridir. Bir kosinüsü $-1$ ile çarpmak, fazını yarım çevrim kaydırmakla aynı
şeydir, çünkü $\cos(\alpha+\pi) = -\cos\alpha$ olur. Demek ki kod, her işaret değiştirdiğinde fazı 180° döndürür. Buna *binary phase shift keying*
(BPSK, ikili faz kaydırmalı anahtarlama) denir.

![Veri biti, kodun chip'leri, taşıyıcı ve bunların çarpımı](figures/ch06-signal-structure.svg)

*Bir sinyalin üç katmanı, ölçeksiz. En alttaki çizgide taşıyıcı, veri ile kodun çarpımının işaret değiştirdiği her yerde yarım çevrim atlar. Veri
bitinin değiştiği anda rastlantıyla kod da işaret değiştirir; bu yüzden orada bir şey olmaz. Gerçekte GPS'in C/A kodunun bir chip'i 1540 taşıyıcı
çevrimi, bir veri biti ise 20 460 chip içerir.*

En eski sivil sinyalde, yani GPS'in L1 üzerindeki **C/A kodunda** (coarse/acquisition; [IS-GPS-200][is-gps-200]) sayılar şöyledir:

| katman | hız | bir öğenin süresi | uzaydaki uzunluğu |
|---|---|---|---|
| taşıyıcı | 1575.42 MHz | 0.63 ns | 0.19 m |
| kodun chip'i | saniyede 1.023 milyon chip | 0.98 µs | 293 m |
| kodun periyodu | 1023 chip | 1 ms | 300 km |
| veri biti | saniyede 50 bit | 20 ms | 6 000 km |
| subframe (alt çerçeve) | 300 bit | 6 s | |

Daha yeni sinyallerin kodları daha hızlı ve daha uzundur ([IS-GPS-705][is-gps-705]). GPS'in L5 sinyali saniyede 10.23 milyon chip gönderir (chip
uzunluğu 29.3 m) ve periyodu 10 230 chip'tir. L1 ve L2 üzerindeki askerî P(Y) kodu aynı hızdadır ve şifrelidir ([IS-GPS-200][is-gps-200]). Jeodezik
alıcılar onu yine de kullanabilir ([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 8. bölüm); bunun için sinyal gücünden kaybettiren yöntemlere
başvururlar (*semi-codeless* izleme). Galileo E1 veya GPS L1C gibi sinyaller kodu ayrıca bir kare dalgayla çarpar. Bu *binary offset carrier* (BOC)
modülasyonu gücü bandın ortasından kenarlara taşır: böylece iki sistem aynı frekansı birbirini daha az rahatsız ederek paylaşabilir ve zamanlama
keskinleşir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 4. bölüm).

**Mesajda ne var?** Başlıca içerik şudur ([IS-GPS-200][is-gps-200]):

* **efemeris** (ephemeris): bu uydunun önümüzdeki saatlerdeki konumunu hesaplamaya yarayan sayılar ([7. bölüm](07-orbits.md)),
* bu uydunun **saat düzeltmesi** ve iç gecikmeleri (7. bölüm),
* gönderilme zamanı; alıcı kodun hangi periyodunu aldığını bundan bilir,
* basit bir iyonosfer modelinin parametreleri ([10. bölüm](10-ionosphere.md)),
* sistem zamanı ile UTC arasındaki fark (2. bölüm),
* uydunun sağlıklı olup olmadığını bildiren bir işaret ve bütün uyduların kaba yörüngeleri (*almanac*, almanak); alıcı nerede arayacağını bunlardan
  bilir.

Saniyede 50 bit ile mesaj yavaştır. Uydunun efemerisi ve saati 18 s sürer ve 30 s'de bir yinelenir. Uzun süre kapalı kalmış bir alıcının ilk konumu
için yaklaşık yarım dakikaya ihtiyaç duyması bundandır.

## 6.5 Gürültünün altındaki sinyali bulmak

### Sinyal ne kadar zayıf?

C/A sinyalinin yerdeki gücü için verilen değer en az $-158.5$ dBW'dir ([IS-GPS-200][is-gps-200]). Desibel, gücün logaritmik bir ölçüsüdür: $-158.5$
dBW, $10^{-15.85}$ W, yani $1.4\times10^{-16}$ W demektir.

Sıcaklığı olan her cisim gürültü yayar. $B$ bant genişliğindeki gürültünün gücü $N_0 B$ kadardır; burada $N_0 = k_B T_n$, Boltzmann sabiti
$k_B = 1.38\times10^{-23}$ J/K, $T_n$ ise 290 K dolayındaki gürültü sıcaklığıdır. Buradan $N_0 = 4\times10^{-21}$ W/Hz, yani $-204$ dBW/Hz bulunur.
C/A sinyali yaklaşık 2 MHz bant genişliği ister. Bu bantta gürültünün gücü şudur:

```math
N_0 B = 4\times10^{-21} \cdot 2\times10^{6} = 8\times10^{-15}\ \text{W}.
```

Bu, sinyalin gücünün neredeyse 60 katıdır. Bir osiloskobun ekranında yalnızca gürültü görürdük. O halde herhangi bir şey nasıl ölçülebilir?

### Korelasyon

Cevap şudur: ne aradığımızı biliyoruz. Alıcı aynı $x$ kodunu kendisi de üretir. Alınan sinyali, $\tau$ gecikmesi kadar kaydırdığı kendi koduyla çarpar
ve ortalamasını alır:

```math
R(\tau) = \frac{1}{T}\int_0^T x(t)\, x(t-\tau)\, dt .
\tag{6.5}
```

Kayma doğruysa her çarpım $(+1)(+1)$ veya $(-1)(-1)$, yani $+1$ olur ve ortalama 1 çıkar. Kayma bir chip'ten daha fazla yanlışsa $+1$ ve $-1$ eşit
sıklıkta görülür ve ortalama 0'a yakındır. $R(\tau)$ fonksiyonuna kodun **otokorelasyonu** (autocorrelation) denir.

Bir chip'ten küçük kaymalarda ne olur? Bir chip'in süresi $T_c$ olsun ve $0 < \tau < T_c$ alalım. Her chip'in $\tau/T_c$ kadarlık bölümünde
kaydırılmış kod hâlâ bir önceki chip'in değerini taşır; burada çarpımların ortalaması 0 olur. Geri kalan $1-\tau/T_c$ kadarlık bölümde iki kod uyuşur
ve çarpımlar 1'dir. İkisini birleştirir, negatif $\tau$ için de simetriyi kullanırsak şunu buluruz:

```math
R(\tau) = \begin{cases} 1 - \dfrac{\lvert\tau\rvert}{T_c}, & \lvert\tau\rvert \le T_c, \\[2mm] \approx 0, & \text{aksi hâlde.} \end{cases}
\tag{6.6}
```

Bu, iki chip genişliğinde bir üçgendir. Tepesinin yeri, alınan kodun gecikmesini gösterir.

Gürültü neden kaybolur? Alınan örnekler $y_i = a x_i + n_i$ olsun; burada $a$ genlik, $n_i$ ise standart sapması $\sigma$ olan bağımsız gürültüdür.
Kayma doğruyken $N$ çarpımın ortalaması şöyledir:

```math
\frac1N\sum_i x_i y_i = a\,\frac1N\sum_i x_i^2 + \frac1N\sum_i x_i n_i = a + \bar n, \qquad
\sigma_{\bar n} = \frac{\sigma}{\sqrt N}.
\tag{6.7}
```

Sinyalin büyüklüğü değişmez. Gürültü ise, her ortalamada olduğu gibi, $\sqrt N$ kat azalır ([4. bölüm](04-least-squares.md)). Güç olarak bakarsak
sinyal/gürültü oranı $N$ kat iyileşir. Bir periyodun 1023 chip'iyle bu 1000 kat, yani 30 dB eder: 60 katlık bir farka karşı fazlasıyla yeterlidir.

Öteki uydular da gürültü gibi işlem görür: kodları bizim aradığımız kodla korelasyonsuzdur. Bütün uyduların aynı frekansta yayın yapabilmesi bu
sayededir.

### Birkaç satır programla bulunan sinyal

C/A kodları rastgele sayılar değildir. [IS-GPS-200][is-gps-200] belgesinde anlatıldığı gibi, her biri on hücreli iki kaydırmalı yazmaçla (shift
register) üretilir. Her adımda yazmaç son hücresini dışarı verir, bütün hücreler bir yer kayar ve ilk hücreye bazı hücrelerin toplamı (modulo 2)
yazılır. Bir uydunun kodu, 1. yazmacın çıktısı ile 2. yazmacın iki hücresinin toplamıdır. Bu iki hücrenin hangileri olduğu uyduyu belirler. Bu tür
kodlara *Gold kodları* denir; birbirleriyle neredeyse korelasyonsuz oldukları kanıtlanabilir ([Gold, 1967][gold-1967]).

```python
def ca_code(prn):
    """One period of the GPS C/A code of PRN 1 to 10 as +1/-1."""
    taps = {1: (2, 6), 2: (3, 7), 3: (4, 8), 4: (5, 9), 5: (1, 9), 6: (2, 10), 7: (1, 8), 8: (2, 9), 9: (3, 10), 10: (2, 3)}
    a, b = taps[prn]
    g1, g2 = [1] * 10, [1] * 10
    chips = []
    for _ in range(1023):
        chips.append(g1[9] ^ g2[a - 1] ^ g2[b - 1])
        g1 = [g1[2] ^ g1[9]] + g1[:9]
        g2 = [g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]] + g2[:9]
    return 1 - 2 * np.array(chips)                # 0 -> +1, 1 -> -1

def correlate(y, x):
    """Average of y(i) x(i - k) for all shifts k (cyclic), with the fast Fourier transform."""
    return np.fft.ifft(np.fft.fft(y) * np.conj(np.fft.fft(x))).real / y.size

x5 = ca_code(5)
r = correlate(x5, x5) * 1023
print("first chips of PRN 5:", (1 - x5[:10]) // 2)
print("autocorrelation x 1023: ", round(r[0]), "at shift 0, other values", np.unique(r[1:].round().astype(int)))
print("cross-correlation with PRN 7 x 1023:", np.unique((correlate(x5, ca_code(7)) * 1023).round().astype(int)))
```

```text
first chips of PRN 5: [1 0 0 1 0 1 1 0 1 1]
autocorrelation x 1023:  1023 at shift 0, other values [-65  -1  63]
cross-correlation with PRN 7 x 1023: [-65  -1  63]
```

İlk on chip, [IS-GPS-200][is-gps-200] belgesinin PRN 5 için verdikleriyle aynıdır (sekizlik (octal) yazımla 1133). Otokorelasyon 0 kaymasında 1023,
bütün öteki kaymalarda mutlak değerce en çok 65'tir. Başka bir uyduyla korelasyon da hiçbir zaman 65'ten, yani yüzde 6'dan büyük olmaz.

Şimdi anteni simüle ediyoruz: gecikmeleri farklı üç uydu ve standart sapması bir sinyalin genliğinin 5 katı, gücü de sinyalin gücünün 25 katı olan
gürültü. Chip başına dört örnek alıyor ve on periyot, yani 10 ms kullanıyoruz.

```python
rng = np.random.default_rng(6)
per_chip, periods = 4, 10
truth = {5: 611.25, 7: 87.50, 9: 300.75}          # delay of the code [chips]
n = 1023 * per_chip
one_period = sum(np.roll(np.repeat(ca_code(p), per_chip), int(d * per_chip)) for p, d in truth.items())
received = np.tile(one_period, periods) + 5.0 * rng.standard_normal(n * periods)

folded = received.reshape(periods, n).mean(axis=0)      # add up the periods
for prn in range(4, 11):
    corr = correlate(folded, np.repeat(ca_code(prn), per_chip))
    k = int(np.argmax(corr))
    scatter = np.std(np.delete(corr, np.arange(k - 4, k + 5) % n))
    verdict = f"found, delay {k / per_chip:6.2f} chips = {k / per_chip * c / 1.023e6 / 1000:7.3f} km" if corr[k] > 6 * scatter else "not there"
    print(f"PRN {prn:2d}: peak {corr[k]:.2f} = {corr[k] / scatter:4.1f} x scatter, {verdict}")
```

```text
PRN  4: peak 0.16 =  3.3 x scatter, not there
PRN  5: peak 0.96 = 18.5 x scatter, found, delay 611.25 chips = 179.128 km
PRN  6: peak 0.18 =  3.4 x scatter, not there
PRN  7: peak 1.06 = 21.0 x scatter, found, delay  87.50 chips =  25.642 km
PRN  8: peak 0.19 =  3.7 x scatter, not there
PRN  9: peak 1.08 = 21.2 x scatter, found, delay 300.75 chips =  88.135 km
PRN 10: peak 0.22 =  4.2 x scatter, not there
```

Yedi kod denendi ve tam da sinyalin içinde bulunan üç uydu, her biri gerçek gecikmesiyle bulundu. Oysa örneklere bakınca sinyal hiç görülmez.

![Alınan örnekler ve bunların kodla korelasyonu](figures/ch06-correlation.svg)

*Simülasyon. Üstte: alınan sinyalin 60 chip'i (gri) ve içinde saklı olan kod (mavi). Altta: 10 ms boyunca bütün gecikmeler için korelasyon. Tepe
açıkça öne çıkar; küçük resim, bunun iki chip genişliğinde bir üçgen olduğunu gösterir.*

**Spread spectrum** (yayılı spektrum) ilkesi budur ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 4. bölüm). Mesajın saniyedeki
50 biti 100 Hz bant genişliğiyle gönderilebilirdi. Kod bunları 2 MHz'e yayar, alıcıdaki korelasyon da gücü yeniden toplar. Sinyal/gürültü oranındaki
kazanç, bant genişliklerinin oranı kadardır. Hızlı kod aynı zamanda istediğimiz şeyi sağlar: zamanda keskin bir işaret.

### Bir sinyalin gücü: C/N0

Sinyal/gürültü oranı, baktığımız bant genişliğine bağlıdır. Bant genişliğine bağlı olmayan bir ölçü, $C$ sinyal gücünün *hertz başına* gürültü gücüne,
yani $N_0$ değerine oranıdır. Buna **C/N0** (*carrier to noise density*) denir ve birimi dB-Hz'dir:

```math
(C/N_0)_{\text{dB-Hz}} = 10\log_{10}\frac{C}{N_0} .
\tag{6.8}
```

Yukarıdaki sayılarla $-158.5 - (-204) = 45.5$ dB-Hz bulunur. Tipik değerler, gökyüzünde yüksekte duran bir uydu için 50 dB-Hz, ufka yakınken 35 ile
40 arası, ağaçların altında ise 30'dan azdır. $T$ süresi boyunca ortalama alındıktan sonra sinyal gücünün gürültü gücüne oranı yaklaşık $(C/N_0) T$
olur: 45 dB-Hz, yani 32 000 Hz ve 1 ms ile 32, 20 ms ile 630. Ölçü dosyalarında her sinyalin C/N0 değeri bulunur. Bir ölçünün kalitesini gösteren en
iyi basit gösterge budur ve ağırlıklandırmada kullanılır ([13. bölüm](13-single-point-positioning.md)).

## 6.6 Havayı paylaşmak: CDMA ve FDMA

Bir odada çok sayıda insan konuşuyor. Her çift ayrı bir dil konuşursa yine de anlaşabilirler: herkes bütün sesleri duyar ama yalnızca kendi dilini
izler. **CDMA** (*code division multiple access*, kod bölmeli çoklu erişim) budur. GPS, Galileo, BeiDou, QZSS ve NavIC sistemlerinin bütün uyduları
aynı frekansta, ama her biri kendi koduyla yayın yapar; alıcı onları korelasyonla ayırır.

Öteki çözümde her çift kendi odasına geçer. **FDMA** (*frequency division multiple access*, frekans bölmeli çoklu erişim) budur ve klasik GLONASS
sinyalleri bu yolu izler. Bütün uydular aynı kodu, ama biraz farklı frekansları kullanır ([GLONASS ICD][glonass-icd]):

```math
f_{G1} = 1602\ \text{MHz} + k\cdot 0.5625\ \text{MHz}, \qquad f_{G2} = 1246\ \text{MHz} + k\cdot 0.4375\ \text{MHz}, \qquad k = -7, \dots, +6 .
\tag{6.9}
```

24 uydu için 14 kanal vardır. Dünya'nın karşılıklı iki yanındaki iki uydu aynı kanalı alır, çünkü yerdeki hiçbir alıcı ikisini birden göremez.

FDMA'nın hassas konum belirleme açısından bir sonucu vardır. Alıcıda her GLONASS uydusunun, frekansına bağlı, kendine özgü küçük bir hatası oluşur
([Wanninger, 2012][wanninger-2012]). Ayrıca dalga boyları uydudan uyduya değişir; bu yüzden ambiguity farkları basit bir yoldan tam sayı olarak elde
edilemez. [20. bölüm](20-glonass.md) bu iki soruna ayrılmıştır. Çevrimle sayılan fazı metreye çevirmek için her uydunun kanal numarasını bilmek
gerekir. Bu numara navigasyon mesajında ve çoğu ölçü dosyasının başlığında bulunur.

## 6.7 Sinyali yakalama ve izleme (acquisition, tracking)

### Yakalama: iki boyutlu bir arama

Alıcı açıldığında ne kodun gecikmesini ne de tam frekansı bilir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 14. bölüm;
[Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 8. bölüm). Uydunun hareketi frekansı 5 kHz'e kadar kaydırır (sonraki kısım), alıcının osilatörü de
buna kendi hatasını ekler. Alıcının ürettiği taşıyıcı kopyasının (replica) frekansı $\delta f$ kadar yanlışsa çarpım, $T$ ortalama süresi içinde
$\delta f T$ çevrim döner ve kendini kısmen yok eder. Dönen bir okun ortalaması şöyledir:

```math
\left\lvert\frac1T\int_0^T e^{\,i 2\pi\,\delta f\, t} dt\right\rvert = \left\lvert\frac{\sin(\pi\,\delta f\, T)}{\pi\,\delta f\, T}\right\rvert .
\tag{6.10}
```

Bu değer $T$ = 1 ms ve $\delta f$ = 500 Hz için 0.64, 1000 Hz için 0'dır. Bu yüzden alıcı bir tabloyu tarar: gecikmenin 1023 chip'inin tamamını yarım
chip'lik adımlarla, $-5$ ile $+5$ kHz arasındaki bütün frekansları da yaklaşık 500 Hz'lik adımlarla. Bu, uydu başına yaklaşık 40 000 hücre eder. Bu
aramaya **acquisition** denir. Daha uzun ortalama daha zayıf sinyalleri de bulur, ama daha sık bir frekans gridi ister.

### Kodu izleme: delay lock loop

Yakalamadan sonra gecikme yarım chip'e, yani 150 m'ye kadar bilinir. Alıcı bundan sonra sinyali *izler*. Artık arama yapmaz, tepeyi takip eder.

Bir tepenin üstünde durunca ortanın neresi olduğu görülmez, çünkü zemin düzdür. Ama zirvenin iki yanına birer ayağımızla bastığımızda iki ayağımız
aynı yükseklikteyse tam ortadayız demektir. Alıcı da böyle yapar. Sinyali bir **erken** (early) kopyayla ($-d/2$ chip kaydırılmış) ve bir **geç**
(late) kopyayla ($+d/2$) korele eder; burada $d$, bir chip'in belirli bir kesridir. O andaki gecikmenin chip cinsinden hatası $\epsilon$ olsun. (6.6)
denkleminden, $\lvert\epsilon\rvert < d/2$ için şunu buluruz:

```math
C_E - C_L = a\Big[1-\Big(\frac d2-\epsilon\Big)\Big] - a\Big[1-\Big(\frac d2+\epsilon\Big)\Big] = 2a\,\epsilon .
\tag{6.11}
```

Fark, hatayla orantılıdır. Alıcı, fark sıfır olana kadar kendi kopyasını kaydırır ve bunu durmadan yapar. Bu kontrol devresine **delay lock loop**
(DLL, gecikme kilitlemeli döngü) denir.

Bunun hassasiyeti nedir ([Van Dierendonck vd., 1992][van-dierendonck-1992])? $C_E$ ve $C_L$ ortalamalarında, standart sapması $\sigma_n$ olan
gürültü vardır. İki kopya chip'in büyük bölümünde örtüşür; bu yüzden gürültüleri korelasyonludur ve korelasyon katsayısı $R(d) = 1-d$ olur. Farkın
varyansı $2\sigma_n^2 - 2\sigma_n^2(1-d) = 2 d \sigma_n^2$ çıkar. Standart sapmayı $2a$ eğimine bölünce şunu elde ederiz:

```math
\sigma_\epsilon = \sqrt{\frac{d}{2}}\;\frac{\sigma_n}{a} = \sqrt{\frac{d\, B_n}{2\, C/N_0}}\quad\text{[chip]} .
\tag{6.12}
```

Son adımda $\sigma_n^2/a^2 = B_n/(C/N_0)$ eşitliğini kullandık. $T = 1/(2B_n)$ süresi içinde tepki veren bir tracking loop, gürültünün ortalamasını bu
süre boyunca alır. $B_n$ değerine loop'un *gürültü bant genişliği* denir. (6.8) denkleminin altındaki metne göre sinyal/gürültü oranı bu durumda
$(C/N_0) T$ olur; tracking loop ise bundan 2 kat daha iyidir, çünkü gürültü (6.13) denklemindeki iki bileşene eşit dağılır ve loop bunlardan yalnızca
sinyali içereni kullanır. Demek ki $a^2/\sigma_n^2 = 2 (C/N_0) T = (C/N_0)/B_n$ olur. C/A kodu için sayılar şöyledir: $d$ = 0.1, $B_n$ = 1 Hz ve C/N0 =
45 dB-Hz ile $\sigma_\epsilon$ = 0.0013 chip, yani 0.37 m bulunur. Büyüklük mertebesi olarak **bir chip uzunluğunun yüzde biri ile binde biri
arasını** aklınızda tutun: bu, C/A kodu için desimetreler ile metreler arasıdır, on kat daha hızlı olan L5 ve E5 kodları için daha iyidir.

### Fazı izleme: phase lock loop

Alıcı bununla aynı anda taşıyıcıyı da izler. Sinyali kendi osilatörünün bir kosinüsüyle ve bir sinüsüyle çarpar ve ortalamasını alır. Kod
giderildikten sonra (kopya artık hizalanmıştır) iki sayı elde edilir: *eş fazlı* (in-phase) ve *dik fazlı* (quadrature) bileşen.

```math
I_p = \frac A2\, m\cos(2\pi\,\delta\phi) + n_I, \qquad Q_p = \frac A2\, m\sin(2\pi\,\delta\phi) + n_Q ,
\tag{6.13}
```

burada $\delta\phi$, alınan taşıyıcının fazı ile kopyanın fazı arasındaki farktır, birimi çevrimdir. Açı $\tan 2\pi\delta\phi = Q_p/I_p$ eşitliğinden
bulunur. Alıcı, açı sıfır olana kadar kopyasının frekansını değiştirir. Buna **phase lock loop** (PLL, faz kilitlemeli döngü) denir. Bundan sonra
kopya, alınan taşıyıcının temiz bir örneğidir ve fazı her an okunabilir.

Veri biti $m=\pm1$, $Q_p/I_p$ oranında sadeleşir. Bu oranı kullanan bir loop (*Costas loop*) bilinmeyen bitlerden etkilenmez. Ama $\delta\phi$ ile
$\delta\phi+\tfrac12$ değerlerini birbirinden ayıramaz; yarım çevrim kaymış olarak kilitlenip kilitlenmediğini sonradan, mesajın bilinen bitlerinden
bulması gerekir. Bu yapılana kadar fazda bir **yarım çevrim ambiguity'si** (half-cycle ambiguity) vardır.

Hassasiyet küçük bir üçgenden bulunur. Loop kilitliyken $I_p$ genliktir, $Q_p$ ise yalnızca gürültüden oluşur. O zaman açı
$\delta\phi = n_Q/(2\pi I_p)$ olur ve şu sonuç çıkar:

```math
\sigma_\phi = \frac{1}{2\pi}\sqrt{\frac{B_n}{C/N_0}}\ \text{[çevrim]}, \qquad \sigma_L = \lambda\,\sigma_\phi .
\tag{6.14}
```

$B_n$ = 15 Hz ve 45 dB-Hz ile $\sigma_\phi$ = 0.0035 çevrim, $\sigma_L$ = 0.7 mm bulunur. Jeodezik alıcıların gerçek ölçülerinde gürültü 1 ile 3 mm
arasındadır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 19. bölüm); bu, yaklaşık olarak **dalga boyunun yüzde biridir**. Faz,
koddan yüz kat kadar daha hassastır. Sonraki bölümlerdeki bütün çabanın nedeni budur.

İki formül de ortalamalar doğrudan simüle edilerek denetlenebilir:

```python
cn0 = 10 ** (45 / 10)                             # 45 dB-Hz as a ratio [Hz]
m = 200_000

d, bn = 0.1, 1.0                                  # code: early-late spacing [chips], bandwidth [Hz]
sn = np.sqrt(bn / cn0)                            # noise of early and late for the amplitude 1
e_noise = rng.standard_normal(m)
l_noise = (1 - d) * e_noise + np.sqrt(1 - (1 - d) ** 2) * rng.standard_normal(m)
eps = sn * (e_noise - l_noise) / 2                # equation (6.11) solved for the error
print(f"code : simulated {eps.std():.5f}, formula {np.sqrt(d * bn / 2 / cn0):.5f} chips = {eps.std() * c / 1.023e6:.2f} m")

bn = 15.0                                         # phase
sn = np.sqrt(bn / cn0)
angle = np.arctan2(sn * rng.standard_normal(m), 1 + sn * rng.standard_normal(m)) / (2 * np.pi)
print(f"phase: simulated {angle.std():.5f}, formula {np.sqrt(bn / cn0) / (2 * np.pi):.5f} cycles = {angle.std() * c / 1575.42e6 * 1000:.2f} mm")
```

```text
code : simulated 0.00126, formula 0.00126 chips = 0.37 m
phase: simulated 0.00346, formula 0.00347 cycles = 0.66 mm
```

Sinyal zayıfsa veya anten ani hareket ederse PLL, DLL kodu kaybetmeden önce fazı kaybeder, çünkü fazın gürültüsü çeyrek çevrimin çok altında kalmak
zorundadır. PLL yeniden kilitlendiğinde başka bir çevrime kilitlenir: buna **cycle slip** denir ([14. bölüm](14-data-quality.md)).

## 6.8 Doppler kayması

Yaklaşan bir ambulansın sesi, uzaklaşanınkinden daha tizdir. Uyduların sinyallerinde de aynı şey olur. Bunu fazdan türeteceğiz, çünkü bu yol faz ile
frekansın nasıl bağlantılı olduğunu hemen gösterir.

Uydu $\phi^s(t) = f t$ fazını göndersin. Alıcı $t$ anında, $\rho(t)/c$ yolculuk süresi kadar önce gönderileni alır (6.3 denklemi):

```math
\phi_{\text{rec}}(t) = f\Big(t-\frac{\rho(t)}{c}\Big) .
```

Alınan frekans bunun türevidir:

```math
f_{\text{rec}} = \frac{d\phi_{\text{rec}}}{dt} = f\Big(1-\frac{\dot\rho}{c}\Big) ,
\qquad D = f_{\text{rec}} - f = -\frac{f}{c}\dot\rho = -\frac{\dot\rho}{\lambda} .
\tag{6.15}
```

Burada $\dot\rho$ uzaklığın değişim hızı (*range rate*), $D$ ise **Doppler kaymasıdır** (Doppler shift). Uydu yaklaşırken ($\dot\rho<0$) Doppler
kayması pozitiftir. Ölçü dosyalarında da aynı işaret kuralı geçerlidir ([Romero, 2020][romero-2020], 4.4 kısmı).

Ne kadar büyük olabilir? Bir GPS uydusu $v$ = 3.87 km/s hızla hareket eder. Bu hızın yalnızca alıcıya doğru olan bileşeni önemlidir. Ufuktaki bir uydu
için bakış doğrultusu Dünya'ya teğettir. O zaman uyduda, alıcı yönü ile Dünya'nın merkezi yönü arasındaki açı $\eta$ olsun; $\sin\eta = R/a$ =
6371/26 560, yani açı 13.9°'dir. Hız, Dünya'nın merkezi yönüne diktir; bu yüzden alıcıya doğru en çok $v\sin\eta = 930$ m/s'lik bir bileşen kalır. Bu
da $D$ = 930/0.1903 = 4.9 kHz verir. Dünya'nın dönmesi alıcıyı uyduyla kabaca aynı yönde taşır; duran bir alıcı için geriye yaklaşık 800 m/s, yani
4 kHz kalır. En yüksek noktasındaki bir uydu için $D$ sıfırdır, çünkü uydu bakış doğrultusuna dik hareket eder.

Doppler kayması başlı başına bir ölçüdür: alıcının hızını verir ([13. bölüm](13-single-point-positioning.md)). İntegrali ise tanıdık bir şeydir.
(6.15) denkleminden şunu buluruz:

```math
-\int_{t_1}^{t_2} D\, dt = \frac{1}{\lambda}\int_{t_1}^{t_2}\dot\rho\, dt = \frac{\rho(t_2)-\rho(t_1)}{\lambda} .
\tag{6.16}
```

Doppler çevrimlerinin toplamı, uzaklıktaki değişimin dalga boyu cinsinden değeridir. Taşıyıcı faz ölçüsü bu birikerek giden toplamdan başka bir şey
değildir; ona **integrated Doppler** (integre Doppler) de denir.

Gerçek bir dosyadan alınan bir parça bunu gösteriyor. ANKR istasyonu, başka büyüklüklerin yanında, `L1` fazını çevrim, `D1` Doppler kaymasını hertz
cinsinden kaydetmiş. Nisan 2010'dan üç uydu ve 30 s arayla iki epok:

```python
from pygnsslab import io
obs = io.read_rinex_obs("tests/data/ankr1000_20min.10o.gz")
print("sat     D1(0 s)    D1(30 s)   mean      -(change of L1)/30 s   range rate [m/s]")
for sat in ("G30", "G05", "G02"):
    L, D = obs.series(sat, "L1C")[:2], obs.series(sat, "D1C")[:2]
    rate = -(L[1] - L[0]) / 30
    print(f"{sat} {D[0]:11.3f} {D[1]:11.3f} {D.mean():11.3f} {rate:15.3f} {-rate * c / 1575.42e6:20.2f}")
```

```text
sat     D1(0 s)    D1(30 s)   mean      -(change of L1)/30 s   range rate [m/s]
G30   -1882.191   -1899.368   -1890.780       -1890.975               359.84
G05     327.286     308.768     318.027         317.767               -60.47
G02   -3481.766   -3488.715   -3485.240       -3485.458               663.26
```

Ortalama Doppler kayması ile fazdaki değişim yaklaşık 0.2 Hz, yani 4 cm/s düzeyinde uyuşur. Kalan fark üç uyduda neredeyse aynıdır. Bütün uydularda
ortak olan bir etki alıcıya aittir; örneğin alıcı saatinin nasıl ayarlandığından gelebilir.

## 6.9 Ölçüler nasıl oluşur

### Pseudorange

DLL, alınan kodun alıcının saatine göre nerede durduğunu bilir. Bu, uzaklık için yetmez: kod her milisaniyede bir yinelenir ve ışık bir milisaniyede
300 km yol alır. Bu yüzden alıcı, bunun *hangi* milisaniye olduğunu bulmak zorundadır. Burada mesaj yardım eder. İçinde her 6 saniyede bir zaman
bilgisi bulunur (haftanın başından beri geçen subframe'lerin sayısı). Alıcı oradan başlayarak bitleri (her biri 20 ms), kod periyotlarını (1 ms),
chip'leri (yaklaşık 1 µs) ve chip'in kesrini sayar. Bunların hepsi birlikte $\tilde t^s$ zamanını verir: sinyal gönderilirken uydunun saatinin
gösterdiği zaman, tıpkı mektubun üzerindeki posta damgası gibi.

Alıcı bu zamanı, sinyalin alındığı anda kendi saatinin gösterdiği $\tilde t_r$ değeriyle karşılaştırır ve farkı ışık hızıyla çarpar:

```math
P = c\,(\tilde t_r - \tilde t^{\,s}) .
\tag{6.17}
```

Buna **pseudorange** veya **kod ölçüsü** (code observation) denir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 19. bölüm). *Pseudo*
(sözde) denmesinin nedeni, iki saatin de yanlış olmasıdır. Alıcı saatindeki 1 µs'lik hata pseudorange'i 300 m değiştirir, ama bu hata bütün uydular
için aynıdır ve kestirilebilir ([1. bölüm](01-the-idea.md)). MEO uydularının sinyalleri 64 ile 96 ms arasında yol alır; pseudorange'ler de 19 000 ile
29 000 km arasındadır. GEO ve IGSO uydularında 36 000 ila 42 000 km, QZSS'in eliptik yörüngelerinde 33 000 ile 45 000 km arasındadırlar.

### Taşıyıcı faz ve ambiguity'si

PLL, alınan taşıyıcının fazını verir. Alıcı bunu kendi osilatörünün fazından çıkarır. Sonuç, yani *vuru fazı* (beat phase), uzaklık her bir dalga boyu
arttığında bir çevrim büyür. Alıcı tam çevrimleri sayar, kesri ise ölçer.

Peki sayma nereden başlar? İlk kilitlenme anında alıcı bir çevrimin kesrini görür, örneğin 0.32. Kendisi ile uydu arasında kaç tam çevrim bulunduğunu
görmez. Sinüs dalgasında posta damgası yoktur. Alıcı keyfî bir tam sayıyla başlar. Bundan sonra, sinyal kesilmediği sürece doğru sayar. Demek ki

```math
\phi(t) = \frac{\rho(t)}{\lambda} + N + \dots
\tag{6.18}
```

yazabiliriz; buradaki bilinmeyen $N$ tam sayısına **ambiguity** denir. Her uydu, her frekans ve her kesintisiz ark için bir tanedir. (Noktalar,
saatlerin ve [8. bölümde](08-observation-equations.md) eklenecek öteki terimlerin yerini tutar. $N$ sayısının işaretini de orada tanımlıyoruz.)

![Uzaklık, faz ölçüsü ve ikisinin arasındaki sabit](figures/ch06-ambiguity.svg)

*Simülasyon. Faz ölçüsü (mavi), uzaklıktaki değişimi (gri) bir sabit kadar kaymış olarak tam tamına izler. Kesintiden sonra alıcı saymaya başka bir
tam sayıyla başlar: sabit artık yenidir.*

Bir benzetme: bir otomobilin yapıldığından beri kaç kilometre gittiğini bilmek istiyorsunuz, ama kilometre sayacı bilinmeyen bir anda sıfırlanmış. O
andan beri gidilen bütün yollar metresine kadar bellidir. Toplam ise, eksik olan tek sayıyı bulana kadar belli değildir. Ambiguity'leri bulmak ve
bunların doğru tam sayılar olduğundan emin olmak, 15 ile 19 arasındaki bölümlerin konusudur.

İki ölçü birbirini tamamlar:

| | kod $P$ | faz $L=\lambda\phi$ |
|---|---|---|
| cetvel | chip, 30 ile 300 m arası | dalga boyu, 0.19 ile 0.25 m arası |
| gürültü | 0.1 ile 1 m arası | 1 ile 3 mm arası |
| yansımalar (multipath) | metrelerce olabilir, genellikle 1 m'nin altında | en çok dalga boyunun dörtte biri, genellikle 1 cm'nin altında ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 15. bölüm) |
| mutlak mı? | evet | hayır, bilinmeyen sabit $N$ |
| kesintiden sonra | olduğu gibi sürer | yeni sabit |

Alıcı genellikle her ikisini de bütün uydular ve frekanslar için saniyede bir veya 30 saniyede bir yazar; hepsi kendi saatinin aynı anına aittir.

## 6.10 Bileşenler, izleme modları ve ölçü kodları

### Veri ve pilot

Modern bir sinyalin aynı taşıyıcı frekans üzerinde iki bileşeni vardır: biri mesajı taşır (**veri** bileşeni), ötekinde bilinen bir koddan başka bir
şey yoktur (**pilot** bileşeni). Pilotta bilinmeyen işaret değişimleri olmaz. Bu yüzden uzun süreler boyunca ortalaması alınabilir, daha zayıf
sinyallerde bile izlenebilir ve yarım çevrim sorunu ortaya çıkmaz.

İki bileşen farklı yollarla ayrılabilir. GPS'in L5 sinyalinde pilotun taşıyıcısı çeyrek çevrim kaydırılmıştır ([IS-GPS-705][is-gps-705]):
bileşenlerden biri bir kosinüsü (I, *in phase*), öteki bir sinüsü (Q, *quadrature*) modüle eder. L2C'de veri ile pilotun chip'leri zaman içinde
dönüşümlü gelir ([IS-GPS-200][is-gps-200]). Galileo'nun E1 sinyalinde ikisi aynı faz üzerinde toplanır ([Galileo OS SIS ICD][galileo-icd]). Alıcı veri
bileşenini, pilotu veya ikisini birlikte izleyebilir. Sonuçlar biraz farklı çıkar; bu yüzden hangisinin kullanıldığı dosyada yazmalıdır.

### RINEX 3'ün üç karakteri

Ölçülerin ortak değişim biçimi olan RINEX, 3. sürümünden beri her ölçüyü üç karakterle tanımlar ([Romero, 2020][romero-2020]):

1. **Tür**: `C` metre cinsinden kod (pseudorange), `L` çevrim cinsinden taşıyıcı faz, `D` Hz cinsinden Doppler kayması, `S` sinyal gücü, genellikle
   dB-Hz cinsinden C/N0.
2. **Bant**: 6.3 kısmındaki tabloda verilen rakam.
3. **Özellik** (attribute): sinyal bileşeni veya izleme biçimi.

Örnekler:

| kod | anlamı |
|---|---|
| `C1C` | GPS: L1'deki C/A kodundan pseudorange. Galileo: E1'in pilot bileşeni C'den |
| `L1C` | aynı sinyalle izlenen taşıyıcı faz |
| `C2W` | GPS: L2'deki şifreli P(Y) kodundan pseudorange, semi-codeless izleme |
| `C2L`, `C2S`, `C2X` | GPS L2C: pilottan (L), veri bileşeninden (S), ikisinden birlikte (X) |
| `C5Q`, `L5Q` | GPS L5 veya Galileo E5a: pilot bileşeni (Q); `I` veri bileşeni, `X` ikisi birlikte |
| `C2I`, `C6I` | BeiDou B1I ve B3I |
| `C1P`, `C5P` | BeiDou B1C ve B2a, pilot (P); ayrıca veri için `D`, ikisi için `X` |
| `S1C` | `C1C` sinyalinin C/N0 değeri |

Bant rakamının anlamı sisteme bağlıdır: BeiDou'nun `C2I` ölçüsü 1561.098 MHz'te, GPS'in `C2W` ölçüsü 1227.60 MHz'te yapılır. Biçimin eski 2. sürümünde
yalnızca iki karakter vardı (`C1`, `P1`, `P2`, `L1`, `L2`, ...) ve izleme biçimi kaydedilmezdi ([Gurtner ve Estey, 2007][gurtner-estey-2007]).

### Aynı bandın sinyalleri birbirine eşit değildir

`C1C` ile `C1W` aynı frekansta, aynı uydudan, aynı antenle ölçülüyorsa birbirine eşit midir? Hayır:

* **Kod bias'ları.** Her sinyal, uydunun ve alıcının elektroniğinden kendi yolunu izleyerek geçer. CODE analiz merkezinin
  ([Dach vd., 2026][dach-2026]) sonraki kısımda kullanılan güne ait bias dosyasında, GPS uydularının C/A kodu L1'deki P(Y) kodundan $-1.2$ ile
  $+2.3$ ns arasında farklıdır; bu, uydular arasında bir metrelik bir yayılma demektir. Sinyallerin mutlak olarak ne kadar geciktiğini ölçemeyiz,
  yalnızca farkları ölçebiliriz. Bu farklar bias dosyalarında bulunur; nasıl kullanıldıklarını [8. bölüm](08-observation-equations.md) gösterir.
* **Fazda çeyrek çevrimler.** İki bileşen birbirine dik fazlıysa (quadrature) taşıyıcıları arasında çeyrek çevrim fark vardır. RINEX 3'te bir bandın
  bütün sinyallerinin fazları tek bir referans sinyaline hizalanmış olmalıdır ([Romero, 2020][romero-2020], 5.2.12 kısmı). Dosyayı yazan yazılımın
  hangi kaydırmayı uyguladığı başlıkta yazar (`SYS / PHASE SHIFT`).
* **Gürültü.** Yavaş kodlar ve semi-codeless izleme, tam güçle alınan hızlı kodlardan daha gürültülüdür.

Özellikleri (attribute) farklı kod ölçülerini birbirine karıştırmayın ve bir zaman serisi içinde birinden ötekine geçmeyin. Fazlarda ise bir bandın
içinde sinyal değiştirmek, ancak hizalama kesinse ve ambiguity yeniden kuruluyorsa olur.

## 6.11 Bir ölçü dosyasına bakış

Aşağıda, İsviçre'deki Zimmerwald istasyonunun (ZIMM) 9 Nisan 2024 gününe ait dosyasının başı görülüyor; bazı satırlar atlanmıştır:

```
     3.04           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE
ZIMM                                                        MARKER NAME
5429R49141          TRIMBLE NETR9       5.56                REC # / TYPE / VERS
99390               TRM29659.00     NONE                    ANT # / TYPE
  4331297.3480   567555.6390  4633133.7280                  APPROX POSITION XYZ
        0.0000        0.0000        0.0000                  ANTENNA: DELTA H/E/N
G   12 C1C L1C S1C C2W L2W S2W C2X L2X S2X C5X L5X S5X      SYS / # / OBS TYPES
    30.000                                                  INTERVAL
G L2X -0.25000                                              SYS / PHASE SHIFT
                                                            END OF HEADER
> 2024  4  9  0  0  0.0000000  0 10        .000000000000
G16  24592558.78106 129234731.17806        36.800    24592562.30101 100702451.16002        15.600
G07  20917789.75008 109923865.23508        50.700    20917793.98808  85655029.07108        53.300 ...
```

Başlıkta, veriyi kullanmak için gerekenler bulunur: istasyon, alıcının ve antenin tipi (kalibrasyon için gerekir, [11. bölüm](11-antennas.md)),
yaklaşık koordinatlar, yerdeki nokta ile anten arasındaki uzaklık ve her sistem için ölçü türlerinin listesi.

Her epok `>` ile başlar: zaman, bir işaret (0, her şeyin normal olduğunu söyler) ve uydu sayısı, burada 10. Ardından her uydu için bir satır gelir.
Uydunun adından sonra her ölçü 16 sütun kaplar: 14 sütun üç ondalıklı sayının kendisine, bir sütun *loss-of-lock indicator* (LLI, kilit kaybı
göstergesi) değerine, bir sütun da 1 ile 9 arasında bir ölçekle sinyal gücüne ayrılmıştır ([Romero, 2020][romero-2020], 6.7 kısmı). Bir şey olmadıysa
LLI boştur veya 0'dır. 1 değeri (veya herhangi bir tek sayı), alıcının önceki epoktan bu yana fazı kaybettiğini, dolayısıyla bir cycle slip
olabileceğini söyler.

İlk sayı, 24592558.781, `C1C` pseudorange'idir. `06` rakamlarını bu sayının parçası gibi okumayın: 0 LLI, 6 ise sinyal gücüdür. Sonraki sayı, çevrim
cinsinden `L1C` fazıdır. Bütün epoklar başlıkta adı verilen zaman ölçeğindedir, burada GPS zamanında; ama *alıcının saatinin* gösterdiği haliyle.

G07 uydusunun iki epokunu alıp her programın ilk yaptığı işi yapıyoruz:

```python
row0 = "G07  20917789.75008 109923865.23508        50.700    20917793.98808  85655029.07108        53.300    20917794.66408  85655017.06808        51.200"
row1 = "G07  20918536.53108 109927789.40008        50.700    20918540.71908  85658086.86108        53.400    20918541.40208  85658074.87308        50.800"
names = "C1C L1C S1C C2W L2W S2W C2X L2X S2X".split()

def parse(row):
    return {n: float(row[3 + 16 * i:17 + 16 * i]) for i, n in enumerate(names)}

o0, o1 = parse(row0), parse(row1)
lam1, lam2 = c / 1575.42e6, c / 1227.60e6
print(f"travel time C1C / c        {o0['C1C'] / c * 1000:10.4f} ms")
print(f"L1 phase in metres         {o0['L1C'] * lam1:14.3f} m, code minus phase {o0['C1C'] - o0['L1C'] * lam1:8.3f} m")
print(f"C2W - C1C                  {o0['C2W'] - o0['C1C']:10.3f} m")
print(f"C2X - C2W                  {o0['C2X'] - o0['C2W']:10.3f} m")
print(f"L2X - L2W                  {o0['L2X'] - o0['L2W']:10.3f} and {o1['L2X'] - o1['L2W']:.3f} cycles")
print(f"change of C1C in 30 s      {o1['C1C'] - o0['C1C']:10.3f} m")
print(f"change of L1C in 30 s      {(o1['L1C'] - o0['L1C']) * lam1:10.3f} m, Doppler {-(o1['L1C'] - o0['L1C']) / 30:.2f} Hz")
print(f"change of L2W in 30 s      {(o1['L2W'] - o0['L2W']) * lam2:10.3f} m")
```

```text
travel time C1C / c           69.7742 ms
L1 phase in metres           20917816.044 m, code minus phase  -26.294 m
C2W - C1C                       4.238 m
C2X - C2W                       0.676 m
L2X - L2W                     -12.003 and -11.988 cycles
change of C1C in 30 s         746.781 m
change of L1C in 30 s         746.744 m, Doppler -130.81 Hz
change of L2W in 30 s         746.744 m
```

Bu birkaç sayıdan ne öğreniyoruz?

* Sinyal 69.8 ms yol almış. Uydu gökyüzünde yüksektedir.
* Metre cinsinden faz, koda yakındır. Bu alıcı, başlangıçtaki keyfî tam sayıyı, arkın başında ikisi kabaca uyuşacak biçimde seçer. $-26$ m'lik fark,
  bilinmeyen sabittir (artı iyonosfer gecikmesinin iki katı, 8. bölüm). Gerçek ambiguity hakkında hiçbir şey söylemez.
* L2'deki kod, L1'dekinden 4.2 m daha uzundur. Bunun bir nedeni, düşük frekansı daha çok geciktiren iyonosferdir. Ama gece yarısı bu, sayının
  yarısından azını açıklar. Büyük bölümü kod bias'larıdır, en başta da alıcınınki. [8. bölüm](08-observation-equations.md) bu istasyon için iki payı
  da bulur (8.8 kısmı).
* Aynı frekanstaki `C2X` ve `C2W` kodları arasında 0.7 m fark vardır: bias'lar ve gürültü.
* `L2X` ve `L2W` fazlarının farkı, 0.01 çevrime kadar bir tam sayıdır. İki farklı keyfî başlangıç sayısı vardır, ama kesir yoktur: başlığın da
  söylediği gibi çeyrek çevrim giderilmiştir.
* Hepsine göre uzaklık (saatler dahil) 30 s içinde 746.7 m artmıştır. İki faz birkaç milimetre içinde uyuşur, kod santimetreler düzeyinde sapar. Bu,
  kodun gürültüsüdür.

## 6.12 Uydu jeodezisinin dosyaları

Yalnızca ölçülerle konum bulunmaz. Yörüngeler, saatler, anten kalibrasyonları ve başka şeyler de gerekir; bunların hepsi, biçimleri uluslararası
anlaşmayla belirlenmiş metin dosyalarıyla paylaşılır. Aşağıdaki tablo kitabın geri kalanı için bir haritadır. Şimdiden aklınızda tutmanız gerekmez.

| biçim | içeriği | üreten | gerektiği bölüm |
|---|---|---|---|
| RINEX observation ([Romero, 2020][romero-2020]) | epok ve uydu başına kod, faz, Doppler, C/N0; istasyon, alıcı, anten | alıcı, istasyon | bu bölüm ve sonrakilerin hepsi |
| RINEX navigation ([Romero, 2020][romero-2020]) | yayın efemerisleri, uydu saatleri, grup gecikmeleri, Klobuchar katsayıları | uydular; istasyonlar toplar | [7](07-orbits.md), [13](13-single-point-positioning.md) |
| RINEX meteorological ([Romero, 2020][romero-2020]) | istasyondaki basınç, sıcaklık, nem | meteoroloji sensörleri | [9](09-troposphere.md), [23](23-atmosphere-sounding.md) |
| SP3 ([Hilla, 2016][hilla-2016]) | 5 veya 15 dakikada bir uyduların hassas konumları, saatleriyle birlikte | IGS'nin analiz merkezleri | [7](07-orbits.md), [15](15-precise-point-positioning.md) |
| RINEX clock ([Ray vd., 2017][ray-2017]) | 30 s veya 5 s aralıkla uyduların ve istasyonların hassas saat hataları | analiz merkezleri | [7](07-orbits.md), [15](15-precise-point-positioning.md) |
| ERP ([IGS, 1998][igs-1998]) | kutup koordinatları, UT1, gün uzunluğu | IERS, analiz merkezleri | [2](02-time.md), [3](03-coordinates.md), [12](12-tides.md) |
| ANTEX ([Rothacher ve Schmid, 2010][rothacher-schmid-2010]) | uydu ve alıcı antenlerinin faz merkezleri | kalibrasyon laboratuvarları, IGS | [11](11-antennas.md) |
| ORBEX ([Loyer vd., 2021][loyer-2021]) | kuaterniyon olarak uyduların duruşu | analiz merkezleri | [11](11-antennas.md) |
| SINEX_BIAS ([Schaer, 2018][schaer-2018]) | uyduların kod ve faz bias'ları (OSB, DSB) | analiz merkezleri | [8](08-observation-equations.md), [19](19-ppp-ar.md) |
| IONEX ([Schaer vd., 1998][schaer-1998]) | iyonosferin elektron içeriği haritaları | analiz merkezleri | [10](10-ionosphere.md), [16](16-uncombined-ppp.md) |
| BLQ | bir istasyonun okyanus gelgiti yüklemesinin genlikleri ve fazları ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm) | yükleme servisleri | [12](12-tides.md) |
| SINEX ([Rothacher ve Thaller, 2006][rothacher-thaller-2006]) | istasyon koordinatları ve kovaryans matrisleri | analiz merkezleri | [22](22-network-adjustment.md), [24](24-time-series.md) |
| SINEX_TRO ([Pacione ve Douša, 2020][pacione-dousa-2020]) | troposferin zenit gecikmeleri ve gradyanları | analiz merkezleri | [23](23-atmosphere-sounding.md) |

*IGS* (International GNSS Service), kurumların ve üniversitelerin gönüllü birliğidir. 400'den fazla istasyon işletir ve tablodaki ürünleri herkese
ücretsiz sunar ([Johnston vd., 2017][johnston-2017]).

### Compact RINEX: farkları saklamak

Modern bir alıcının 30 s aralıklı bir günlük ölçüleri, RINEX metni olarak yaklaşık 30 MB tutar. Sayılar uzundur ama düzgün değişir.
[Hatanaka (2008)][hatanaka-2008] bu yüzden farkları saklar. Yöntemi, G07 uydusunun ardışık epoklardaki fazlarıyla anlamak kolaydır. Fazları 0.001
çevrim birimiyle tam sayı olarak yazıyor ve arka arkaya fark alıyoruz:

```python
obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz")
L = np.round(obs.series("G07", "L1C")[:9] * 1000).astype(np.int64)
print("phase         ", L)
for order in (1, 2, 3):
    print(f"difference {order}  ", np.diff(L, order))
start = [np.diff(L, order)[0] for order in (0, 1, 2)]      # what the file stores once
back = np.diff(L, 3)
for first in reversed(start):                               # sum up three times
    back = np.concatenate([[first], first + np.cumsum(back)])
print("recovered exactly:", bool(np.all(back == L)))
```

```text
phase          [109923865235 109927789400 109932174243 109937019286 109942322839
 109948084299 109954302250 109960976492 109968106967]
difference 1   [3924165 4384843 4845043 5303553 5761460 6217951 6674242 7130475]
difference 2   [460678 460200 458510 457907 456491 456291 456233]
difference 3   [ -478 -1690  -603 -1416  -200   -58]
recovered exactly: True
```

Faz için on iki basamak gerekir, üçüncü farkı için dört veya daha az. Dosya ilk değerleri, sonra da yalnızca üçüncü farkları saklar; üç kez toplayınca
başlangıçtaki değerler hiç kayıpsız, tam olarak geri gelir. İki epok arasında değişmeyen metnin, örneğin uydu listesinin yerine boşluk konur. Bu
örnekteki dosyada metin 561 kB'den 192 kB'ye iner; sıradan bir sıkıştırma programı bunu 72 kB yapar (farklar alınmadan 166 kB). Böyle dosyaların
uzantısı `.crx` olur (eski adlarda `o` yerine `d`) ve programlar bunları okurken açar. Demek ki Hatanaka sıkıştırması veride hiçbir şeyi değiştirmez.

## 6.13 Sık karşılaşılan yanlış anlamalar

* **"Uydu benim nerede olduğumu ölçüyor."** Uydular yalnızca gönderir. Bütün ölçme ve hesaplama alıcıda yapılır. Sinyalleri sınırsız sayıda kullanıcı
  kullanabilir.
* **"C/N0, sinyal/gürültü oranıdır."** Birimi dB-Hz'dir ve bant genişliğinin hertz'i başına bir orandır. Sinyal/gürültü oranı için ayrıca bir bant
  genişliği veya ortalama süresi gerekir.
* **"Faz koddan daha doğrudur."** Faz daha *hassastır*. Ambiguity bilinmeden mutlak uzaklık hakkında hiçbir şey söylemez.
* **"`L1` bir uzaklıktır."** RINEX dosyalarındaki fazlar çevrim cinsindendir. Dalga boyuyla, GLONASS'ta uydunun kanalına ait dalga boyuyla çarpın.
* **"Dosyadaki zaman gerçek zamandır."** Alıcı saatinin zamanıdır. Bazı alıcılar saat hatasını bir mikrosaniyenin, bazıları ancak bir milisaniyenin altında
  tutar ([14. bölüm](14-data-quality.md)).
* **"`C1C` ve `C1W` aynı şeyin iki ölçüsüdür, o halde ortalamasını alırım."** Bias'ları farklıdır. Ortalama ikisinden hiçbirine ait olmaz.
* **"Ondalıkların arkasındaki rakam sayıya aittir."** Üçüncü ondalıktan sonraki iki karakter LLI ve sinyal gücüdür.

## Özet

* Frekansı $f$ olan bir dalganın dalga boyu $\lambda = c/f$ olur; GNSS için 19 ile 25 cm arasındadır. Uydu ile alıcı arasında $\rho/\lambda$ çevrim
  bulunur.
* Sinyal; taşıyıcının, kodun ve verinin çarpımıdır. Kod bilinir, rastgele görünür ve ya her uyduda farklıdır (CDMA) ya da farklı frekanslarda aynıdır
  (FDMA, GLONASS).
* Bilinen kodla korelasyon, sinyali kendisinden çok daha güçlü olan gürültünün içinden çıkarır. Otokorelasyon bir üçgendir,
  $R(\tau) = 1-\lvert\tau\rvert/T_c$, ve tepesi gecikmeyi gösterir.
* DLL kodu izler, $\sigma_\epsilon = \sqrt{d B_n/(2 C/N_0)}$ chip; PLL taşıyıcıyı izler, $\sigma_\phi = \sqrt{B_n/(C/N_0)}/2\pi$ çevrim. Büyüklük
  mertebeleri: kod için desimetreler, faz için milimetreler.
* Pseudorange $P = c(\tilde t_r-\tilde t^s)$ ile verilir: iki saat okumasının farkıdır.
* Doppler kayması $D = -\dot\rho/\lambda$ ile verilir. Faz ölçüsü integre Doppler'dir; her arkın başında bilinmeyen bir $N$ tam sayısı vardır.
* RINEX 3 her ölçüyü tür, bant ve özellikle tanımlar, örneğin `L5Q`. Aynı bandın sinyallerinin kod bias'ları farklıdır; fazları ise birbirine
  hizalanmıştır.

## Alıştırmalar

**6.1** 1176.45 MHz'teki taşıyıcının dalga boyunu ve saniyede 10.23 milyon chip gönderen kodun bir chip'inin uzunluğunu hesaplayın. Bir chip'e kaç
taşıyıcı çevrimi sığar?

**6.2** Bir uydunun sinyali 38 dB-Hz ile alınıyor. (a) C/N0 düz bir sayı olarak kaçtır? (b) 1 ms ve 20 ms boyunca ortalama alındıktan sonra
sinyal/gürültü oranı ne kadardır? (c) Loop bant genişliği 15 Hz ise L1'de fazın gürültüsü kaç milimetredir?

**6.3** 6.11 kısmında G16 uydusunun satırı `G16  24592558.78106 129234731.17806        36.800` ile başlıyor. `C1C` için pseudorange'i, LLI'yı ve
sinyal gücü rakamını yazın, fazı da metreye çevirin.

**6.4** Bir L1 faz ölçüsü 30 s içinde 54 689.977 çevrim artıyor. (a) Uzaklık (saatler dahil) kaç metre değişti? (b) Ortalama Doppler kayması,
işaretiyle birlikte, nedir? (c) Uydu yaklaşıyor mu?

**6.5** Frekans hatası en çok $0.26/T$ ise korelasyonun güç kaybının en çok 1 dB olduğunu (6.10) denkleminden gösterin. Ortalama süresi 1 ms'den
20 ms'ye çıkarılırsa bu, frekans adımlarının sayısı için ne demektir?

**6.6** $N$ chip'li iki bağımsız rastgele kodun (eşit olasılıkla $\pm1$) çarpımının bir periyottaki ortalaması için beklenen değerin 0, standart
sapmanın $1/\sqrt N$ olduğunu kanıtlayın. C/A kodlarının en büyük değeri olan 65/1023 ile karşılaştırın.

**6.7** (Bilgisayar.) 6.5 kısmındaki simülasyona bilinmeyen bir Doppler kayması ekleyin: alınan sinyal karmaşık bir sayı,
$y = x(t-\tau) e^{i2\pi\delta f t}$ artı gürültü olsun; $\delta f$ = 2300 Hz ve 1 ms'lik bir periyot alın. Gecikme ve frekans üzerinde arama yapın ve
500 Hz'lik her frekans adımı için en büyük korelasyonu gösterin.

**6.8** İki alıcı aynı anteni kullanıyor. Pseudorange hatasının hangi parçaları ikisinde de aynıdır, hangileri farklıdır? Alıcıların gürültüsünü
ölçmek için verilerinden neyi hesaplardınız? (Bunu [8. bölümde](08-observation-equations.md) yapıyoruz.)

## Nerede kullanılıyor

* `pygnsslab.gnss`: sistemlerin harfleri, `FREQUENCIES`, `frequency()` (GLONASS kanalıyla), `wavelength()`, izleme özelliklerinin tercih sırası
  (`ATTRIBUTE_PRIORITY`, `pick_signal`) ve RINEX 2 adlarının çevrilmesi.
* `pygnsslab.constants`: ışık hızı ve bütün öteki sabitler.
* `pygnsslab.io`: 6.12 kısmındaki tablonun her biçimi için bir okuyucu (`read_rinex_obs`, `read_rinex_nav`, `read_sp3`, `read_rinex_clk`,
  `read_antex`, `read_orbex`, `read_bias`, `read_ionex`, `read_erp`, `read_blq`, `read_sinex`, `read_sinex_tro`); `read` biçimi kendisi tanır.
  `io.hatanaka` Compact RINEX dosyalarını açar.
* `pygnsslab.positioning.observables.select_signals`: her uydu için kapsamı en iyi olan izleme modunu seçer ve fazları metreye çevirir.
* `pygnsslab.positioning.weighting`: yükseklik açısından, sinyal türünden veya C/N0'dan kodun standart sapmaları.

Yazılım, alıcının bıraktığı yerden başlar: ölçü dosyalarını okur, ham sinyalleri işlemez. RINEX 2 dosyalarında hangi izleme modunun kullanıldığı
yazmaz; yazılım en yaygın olanı varsayar.

## Okuma önerileri

* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: bütün sistemler, sinyaller ve alıcılar üzerine bölümleri olan el kitabı.
* Arayüz kontrol belgeleri (interface control document) sinyalleri ve mesajları kesin olarak tanımlar: GPS için [IS-GPS-200][is-gps-200] (L1, L2) ve
  [IS-GPS-705][is-gps-705] (L5), ayrıca [Galileo OS SIS ICD][galileo-icd], [BeiDou ICD][beidou-icd], [GLONASS ICD][glonass-icd],
  [IS-QZSS-PNT][is-qzss-pnt] ve [NavIC ICD][navic-icd].
* [Romero (2020)][romero-2020]; [Gini ve Hauschild (2024)][gini-hauschild-2024]: RINEX'in 3.05 ve 4.02 biçimleri, bütün ölçü kodlarının tablolarıyla.
* [Hatanaka (2008)][hatanaka-2008]: sıkıştırma biçimi.
* [Kaplan ve Hegarty (2017)][kaplan-hegarty-2017]: GPS ve GNSS ders kitabı; 2.6 kısmı Doppler ölçülerinden hız bulmayı ele alır.
* [Johnston vd. (2017)][johnston-2017]: International GNSS Service ve ürünleri.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[dach-2026]: appendix-e-bibliography.md#dach-2026
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[gold-1967]: appendix-e-bibliography.md#gold-1967
[gurtner-estey-2007]: appendix-e-bibliography.md#gurtner-estey-2007
[hatanaka-2008]: appendix-e-bibliography.md#hatanaka-2008
[hilla-2016]: appendix-e-bibliography.md#hilla-2016
[igs-1998]: appendix-e-bibliography.md#igs-1998
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-gps-705]: appendix-e-bibliography.md#is-gps-705
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[navic-icd]: appendix-e-bibliography.md#navic-icd
[pacione-dousa-2020]: appendix-e-bibliography.md#pacione-dousa-2020
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[ray-2017]: appendix-e-bibliography.md#ray-2017
[romero-2020]: appendix-e-bibliography.md#romero-2020
[rothacher-schmid-2010]: appendix-e-bibliography.md#rothacher-schmid-2010
[rothacher-thaller-2006]: appendix-e-bibliography.md#rothacher-thaller-2006
[schaer-1998]: appendix-e-bibliography.md#schaer-1998
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[steigenberger-2018]: appendix-e-bibliography.md#steigenberger-2018
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[van-dierendonck-1992]: appendix-e-bibliography.md#van-dierendonck-1992
[wanninger-2012]: appendix-e-bibliography.md#wanninger-2012
