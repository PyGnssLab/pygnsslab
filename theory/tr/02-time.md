# 2. Zaman

[1. bölümün](01-the-idea.md) gösterdiği gibi, uydularla konum belirleme uzaklıkları saatlerle ölçer. Bu bölüm bundan doğan soruları yanıtlıyor: Bir saat neyi gösterir ve ne kadar hatalıdır? Uydular hangi zamanı kullanır, bu zamanın duvarımızdaki saatle
ilişkisi nedir? Bir anı, bilgisayar nanosaniyeleri yitirmeyecek biçimde nasıl yazarız? Yörüngedeki saatler neden yerdekilerden farklı hızda işler? Bölüm için yalnız 1. bölüm, türev ve integral için de [ek A](appendix-a-mathematics.md) gerekir.

## 2.1 Bir saat neyi ölçer?

### Salınımları saymak

Her saatin iki parçası vardır: düzgün salınan bir şey ve sayan bir şey. Sarkaçlı saatte sarkaç salınır, çarklar sayar. Kol saatinde bir kuvars kristali saniyede 32 768 kez titreşir, küçük bir devre de sayar. Atom saatinde salınan şey, atomların iki enerji
düzeyi arasında geçiş yaparken soğurduğu ya da yaydığı ışınımdır. Bütün sezyum atomları özdeştir; bu yüzden bu frekans her yerde aynıdır, aşınmaz ve yanlış ayarlanamaz. Birimi de bu nedenle o tanımlar: **bir saniye, sezyum-133 atomunun belirli bir
geçişindeki ışınımın 9 192 631 770 periyodunun süresidir** ([BIPM, 2019][bipm-2019]).

Bir saat, saydığı salınım sayısının, osilatörün *sahip olması gereken* frekansa, yani $f_0$ değerine bölümünü gösterir. Gerçek bir osilatörün frekansı ise $f = f_0(1 + a)$ olur; burada $a$ çok küçük bir sayıdır ve ona **bağıl frekans hatası** denir. Gerçek
zamanla $\Delta t$ kadar süre geçtiğinde saat $f\Delta t$ salınım sayar ve dolayısıyla şunu gösterir:

```math
\frac{f\,\Delta t}{f_0} = (1+a)\,\Delta t = \Delta t + a\,\Delta t . \tag{2.1}
```

Hata zamanla, saniyede $a$ saniye büyür. $a$ sabitse ve saatin $t_0$ anındaki hatası $a_0$ ise, $t$ anındaki hatası $a_0 + a (t-t_0)$ olur. Frekansın kendisi de $a(t) = a_1 + 2a_2(t-t_0)$ biçiminde sürükleniyorsa bütün küçük zaman aralıklarının hatalarını
toplarız; bu da bir integraldir:

```math
dt(t) = a_0 + \int_{t_0}^{t} a(t')\,dt' = a_0 + a_1\,(t-t_0) + a_2\,(t-t_0)^2 . \tag{2.2}
```

(Soldaki $dt$, bir diferansiyel değil, saat hatasının alışılmış simgesidir. Talihsiz bir seçimdir, ama herkes böyle yazar.) İşaret kuralımız bütün kitapta aynıdır: $dt > 0$ ise **saat ileridedir** ve $t_{\text{saat}} = t_{\text{gerçek}} + dt$ gösterir.

Bir GPS uydusunun kendi saati hakkında yayınladığı bilgi tam olarak (2.2) eşitliğidir: üç sayı, $a_0$, $a_1$, $a_2$ ile bir referans zamanı $t_0$. Arayüz belgesi (interface specification) bu zamana "clock data reference time" der
([IS-GPS-200][is-gps-200]). 9 Nisan 2024'te saat 0'da G01 uydusu $a_0 = 1.787501\times10^{-4}$ s, $a_1 = 2.387\times10^{-12}$ ve $a_2 = 0$ değerlerini yayınladı. İki saat sonra, $t - t_0 = 7200$ s iken, saat hatası şöyleydi:

```math
1.787501\times10^{-4}\ \text{s} + 2.387\times10^{-12}\cdot 7200\ \text{s} = 1.787673\times10^{-4}\ \text{s} .
```

$c$ ile çarpılırsa bu 53.59 km eder. Bu uydunun saat düzeltmesini yok sayan bir alıcı onlarca kilometre yanılırdı. İki saat içindeki değişim yalnız 17.2 nanosaniyedir, ama o bile 5.2 m eder.

### Saatler ne kadar iyidir?

Aşağıdaki tablo, alışıldığı ölçüde kalibre edilmiş saatler için bağıl frekans hatasının tipik değerlerini ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 5. bölüm) ve bunlardan çıkan sonuçları veriyor. Bunlar büyüklük mertebeleridir; tek tek saatler
birbirinden çok farklıdır.

| saat | bağıl frekans hatası | bir gün sonraki zaman hatası | uzaklık olarak |
|---|---:|---:|---:|
| kol saatindeki kuvars | $10^{-5}$ | 0.9 s | 260 000 km |
| alıcıdaki sıcaklık dengelemeli kuvars | $10^{-6}$ | 0.09 s | 26 000 km |
| fırın kontrollü kuvars | $10^{-9}$ | 90 µs | 26 km |
| uydudaki rubidyum ya da sezyum saati | $10^{-13}$ | 9 ns | 2.6 m |
| hidrojen maseri | $10^{-14}$ | 0.9 ns | 26 cm |

Bundan iki sonuç çıkar. Alıcı saati metre düzeyinde umutsuz durumdadır; bu yüzden hatası, 1. bölümdeki gibi, her epokta yeniden kestirilir. Uydulardaki saatler bile bir günde metrelerce kayar; bu yüzden uyduların yayınladığı düzeltme tekrar tekrar, normalde
birkaç saatte bir yenilenmelidir. Santimetre düzeyi için bu da yetmez. Precise point positioning (PPP), analiz merkezlerinin ölçülerden sonradan hesapladığı, 30 saniyede bir ya da daha sık verilen uydu saat düzeltmelerini kullanır ([7. bölüm](07-orbits.md)).

### Frekans hataları sabit değildir: Allan sapması fikri

Frekans hatası sabit olsaydı onu bir kez ölçer ve sonsuza dek düzeltirdik. Önemli olan, ne kadar *değiştiğidir*. Bu şöyle anlatılır: Zamanı $\tau$ uzunluğunda aralıklara bölün; $\bar a_k$, $k$ numaralı aralıktaki ortalama frekans hatası olsun. **Allan sapması**
(Allan deviation) komşu aralıkları karşılaştırır ([Allan, 1966][allan-1966]):

```math
\sigma_a(\tau) = \sqrt{\tfrac12\,\overline{(\bar a_{k+1} - \bar a_k)^2}} , \tag{2.3}
```

Buradaki üst çizgi bütün çiftler üzerinden alınan ortalamadır. $\tfrac12$ çarpanının nedeni, iki bağımsız değerin farkının varyansının tek bir değerinkinin iki katı olmasıdır. $\tau\sigma_a(\tau)$ sayısı, saat hatasının $\tau$ süresi için aşağı yukarı ne kadar iyi öngörülebileceğini
söyler: son aralığın frekansını bir sonraki aralık için kullanırsanız öngörü kabaca bu kadar yanılır.

Komşu anlardaki frekans hataları birbirinden bağımsızsa (beyaz frekans gürültüsü), ortalamayı dört kat uzun bir $\tau$ süresi boyunca almak hatayı yarıya indirir; yani $\sigma_a \propto 1/\sqrt\tau$ olur. Atom saatlerinde dakikalar ve saatler ölçeğinde görülen budur. Bir simülasyon bunu
gösteriyor.

```python
import numpy as np

rng = np.random.default_rng(3)
a = rng.normal(0.0, 1e-11, 400_000)        # frequency error of every second (simulated)
print("tau [s]   Allan deviation   prediction error [ns]   [mm]")
for tau in (1, 16, 256, 4096):
    means = a[: a.size // tau * tau].reshape(-1, tau).mean(axis=1)
    allan = np.sqrt(0.5 * np.mean(np.diff(means) ** 2))
    print(f"{tau:6d}  {allan:15.1e}  {1e9 * tau * allan:18.3f}  {299792458e3 * tau * allan:12.1f}")
```

```text
tau [s]   Allan deviation   prediction error [ns]   [mm]
     1          1.0e-11               0.010           3.0
    16          2.5e-12               0.040          12.0
   256          6.2e-13               0.158          47.4
  4096          1.7e-13               0.677         203.1
```

$\tau$ on altı katına çıkınca sapma dört kat azalıyor, öngörü hatası ise yine de $\sqrt\tau$ ile büyüyor. Hiçbir saat sonsuza dek öngörülemez.

## 2.2 Zaman ölçekleri: atom zamanı, UTC ve artık saniyeler

Bir **zaman ölçeği** iki şey üzerinde anlaşmaktır: saniyenin uzunluğu ve saymaya hangi andan başlandığı ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 2. bölüm).

**TAI**, yani uluslararası atom zamanı, dünyanın dört bir yanındaki laboratuvarlarda bulunan birkaç yüz atom saatinin ortalamasıdır. Saniyesi, teknolojinin elverdiği en iyi biçimde gerçekleştirilmiş sezyum atomu saniyesidir. TAI geceyi ve gündüzü bilmez.

**UT1**, yani evrensel zaman, bunun tam karşıtıdır. Dünya'nın dönmüş olduğu açının zaman olarak ifadesidir. UT1 öğleninde ortalama Güneş, Greenwich'in üzerindedir. Ama Dünya kötü bir saattir. Gelgitler onu yavaşlatır; atmosferde, okyanuslarda ve çekirdekte kütleler yer
değiştirince hızı değişir. Günümüzde Güneş'e göre bir dönüş, 86 400 atom saniyesinden bir milisaniye kadar uzun ya da kısa sürer; uzun vadede ise Dünya geri kalır.

**UTC**, yani eşgüdümlü evrensel zaman, duvar saatlerimizin (saat dilimi eklenmiş olarak) gösterdiği ara çözümdür. Atom saniyeleriyle işler, ama Dünya'nın dönüşünden en çok 0.9 saniye ayrılmasına izin verilir:

```math
\lvert \text{UT1} - \text{UTC} \rvert < 0.9\ \text{s} . \tag{2.4}
```

Fark bundan büyük olacak gibi görünürse Haziran ya da Aralık sonunda bir **artık saniye** (leap second) eklenir: 23:59:59'dan sonra 23:59:60, ancak ondan sonra 00:00:00 gelir. Bu yüzden TAI ile UTC arasındaki fark her zaman tam saniyedir ve basamak basamak büyür.
Sistemin başladığı 1 Ocak 1972'de 10 s idi, 1 Ocak 2017'den beri 37 s'dir. Artık saniyeler önceden hesaplanamaz, çünkü Dünya'nın dönüşünü kimse yıllar öncesinden öngöremez; yaklaşık yarım yıl önce duyurulurlar. Metre Konvansiyonu'na üye devletler 2022'de
([CGPM, 2022][cgpm-2022]) en geç 2035'ten başlayarak 0.9 s'den büyük bir farka izin vermeye karar verdi; dolayısıyla artık saniyeler seyrekleşecek ya da ortadan kalkacak.

![UTC'nin 1972'den beri atom zamanına göre basamakları ve GPS ile BeiDou zamanının sabit farkları](figures/ch02-scales.svg)

*TAI eksi öteki zaman ölçekleri. UTC, her artık saniyede atom zamanının bir saniye daha gerisinde kalır. GPS zamanı 1980'de UTC ile aynıydı ve o günden beri TAI ile arasını korudu; BeiDou zamanı 2006'da UTC ile aynıydı.*

**TT**, yani yersel zaman (terrestrial time), Güneş'in, Ay'ın ve gezegenlerin konumları için kullanılır. TAI ile aynı hızda işler; aradaki fark tarihsel nedenlerden kalmıştır ([Petit ve Luzum, 2010][petit-luzum-2010], 10. bölüm):

```math
\text{TT} = \text{TAI} + 32.184\ \text{s} . \tag{2.5}
```

## 2.3 Navigasyon sistemlerinin zamanları

Bir navigasyon sisteminde artık saniye olmamalıdır. Artık saniye sırasında saatin kaç olduğu belirsizleşir ve o ana denk gelen her uzaklık ölçüsü 300 000 km hatalı çıkardı. Bu yüzden sistemler kesintisiz akan, kendilerine ait atom zamanı ölçekleri kullanır. Böyle bir sistem
başlatılırken zamanı o anın UTC'sine ayarlanmıştır. Ondan sonra UTC artık saniyeler aldı, navigasyon zamanı almadı.

**GPS zamanı** (GPST) 6 Ocak 1980'de, UTC ile saat 0'da başladı ([IS-GPS-200][is-gps-200]). O sırada TAI eksi UTC 19 s idi. GPS zamanı TAI ile arasındaki bu farkı korudu:

```math
\text{GPST} = \text{TAI} - 19\ \text{s}, \qquad
\text{GPST} - \text{UTC} = (\text{TAI} - \text{UTC}) - 19\ \text{s} . \tag{2.6}
```

Bu fark 2017'den beri $37 - 19 = 18$ s'dir. GPS zamanını gösteren bir alıcı resmî saatten 18 s ileridedir.

**Galileo sistem zamanı**, saniyeleri GPS zamanıyla aynı olacak biçimde tanımlandı; hafta sayımı 22 Ağustos 1999'da başlar ([Galileo OS SIS ICD][galileo-icd]). **BeiDou zamanı** (BDT) 1 Ocak 2006'da, UTC ile saat 0'da başladı ([BeiDou ICD][beidou-icd]); o sırada TAI eksi UTC
33 s idi:

```math
\text{BDT} = \text{TAI} - 33\ \text{s} = \text{GPST} - 14\ \text{s} . \tag{2.7}
```

**GLONASS zamanı** bunun dışındadır. Rusya'nın UTC'sini artık saniyeleriyle birlikte izler ve ona üç saat ekler (Moskova saati; [GLONASS ICD][glonass-icd]). Ölçü dosyalarının alışılmış biçimi olan RINEX dosyalarında ([6. bölüm](06-signals.md)) GLONASS mesajlarının epokları, dosyada yalnız GLONASS varsa ölçülerin epokları da, bu üç saat olmadan, UTC olarak verilir ([Gini ve Hauschild, 2024][gini-hauschild-2024], 4.1 kısmı). QZSS ve NavIC, GPS zamanının saniyelerini kullanır ([IS-QZSS-PNT][is-qzss-pnt]; [NavIC ICD][navic-icd]).

Aynı an, bütün ölçeklerde şöyle görünür:

| ölçek | 9 Nisan 2024, GPS zamanıyla öğlen | GPST'den farkı |
|---|---|---:|
| GPS, Galileo, QZSS | 12:00:00.000 | 0 |
| BeiDou | 11:59:46.000 | $-14$ s |
| UTC | 11:59:42.000 | $-18$ s |
| GLONASS (Moskova) | 14:59:42.000 | $+3$ h $-18$ s |
| TAI | 12:00:19.000 | $+19$ s |
| TT | 12:00:51.184 | $+51.184$ s |

Biri GPS zamanı ile UTC'yi karıştırırsa ne olur? Uydular 3.9 km/s hızla hareket eder. 18 s içinde 70 km yol alırlar. Yörüngeyi yanlış anda hesaplayan bir program her uyduyu gerçek yerinden 70 km öteye koyar ve konum anlamsız çıkar. Bu büyüklükteki yanlışlar en azından fark
edilir. Tehlikeli olanlar daha küçükleridir.

### Tam saniyeler işin yalnız yarısıdır

Yukarıdaki bağıntılar, tam saniyelerin tanımı olarak kesindir. Gerçekte her sistemin kendi saatleri vardır ve bunlar birbiriyle uyuşacak biçimde ayarlanır. Sistemler arasında birkaç nanosaniyeden birkaç on nanosaniyeye varan farklar kalır
([Gini ve Hauschild, 2024][gini-hauschild-2024], 4.1 kısmı); 10 ns ise 3 m eder. Ayrıca her alıcı, sistemlerin sinyallerini kendi elektroniğinde farklı miktarlarda geciktirir. Bu yüzden birkaç sistemi birleştiren bir program, her sistem için bir alıcı saati ya da bir
saat ile bir fark kestirir; bu farka **inter-system bias** (sistemler arası bias) denir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 21. bölüm). Bunun bedeli sistem başına bir bilinmeyen daha demektir. Yalnız bir uydusu görünen ikinci bir sistemin hiçbir
şey kazandırmamasının nedeni de budur ([13. bölüm](13-single-point-positioning.md)).

## 2.4 Bir an nasıl yazılır?

### Haftalar ve hafta saniyeleri

GPS zamanı, bir pazar günü olan 6 Ocak 1980'den başlayarak haftalarla sayar. Bir an, **GPS haftası** $w$ ve 0 ile 604 799 arasındaki **hafta saniyesi** (seconds of week) $s$ ile verilir:

```math
\text{6 Ocak 1980'den beri geçen saniye} = 604\,800\,w + s . \tag{2.8}
```

Uydular mesajlarında bu yazımı yineler. GPS'in ilk mesajında hafta numarası için yalnız 10 bit, yani 1024 değer vardı ([IS-GPS-200][is-gps-200]). 1023'ten sonra sayaç yeniden 0'dan başlar; buna **hafta sayacının sıfırlanması** (week rollover) denir. $1024$ hafta 19.6 yıldır. Bu,
22 Ağustos 1999'da ve 7 Nisan 2019'da oldu; bir sonraki 21 Kasım 2038'de olacak. Eski alıcılar o zaman 19.6 yıl öncesinin tarihini gösterir. Çaresi, yaklaşık tarihi başka bir kaynaktan bilmektir. $w_{\text{a}}$, örneğin bir dosyanın tarihinden alınan yaklaşık hafta, $w_{10}$ da
yayınlanan numara ise tam numara şudur:

```math
w = w_{10} + 1024\cdot\mathrm{round}\!\left(\frac{w_{\text a} - w_{10}}{1024}\right) , \tag{2.9}
```

Yaklaşık tarihin hatası 9.8 yıldan küçük olduğu sürece bu doğrudur. GPS'in yeni mesajlarında, Galileo ve BeiDou'nun mesajlarında daha çok bit vardır: 12 bit ile Galileo'nun sayacı 78 yıl, 13 bit ile BeiDou'nunki 157 yıl sürer
([Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]).

### Günleri saymak: Jülyen tarihi

Takvim tarihleri hesap için elverişsizdir, çünkü ayların ve yılların uzunlukları farklıdır. Bu yüzden gökbilimciler günleri numaralar ([Montenbruck ve Gill, 2000][montenbruck-gill-2000], ek A). **Jülyen tarihi** (Julian date, JD), çok eski bir andan (Jülyen takvimiyle MÖ 4713 yılının
1 Ocak günü öğleninden) beri geçen günleri sayar. Sayılar büyüktür ve gün öğlenleyin başlar. Uygulamada kullanmak için **modifiye Jülyen tarihi** (modified Julian date) vardır:

```math
\text{MJD} = \text{JD} - 2\,400\,000.5 , \tag{2.10}
```

Burada gün gece yarısı başlar ve sayı 17 Kasım 1858'de sıfırdır. 6 Ocak 1980'in MJD değeri 44 244'tür. Buradan şu bulunur:

```math
w = \left\lfloor \frac{\text{MJD} - 44\,244}{7} \right\rfloor , \qquad s = 86\,400\,(\text{MJD} - 44\,244 - 7w) . \tag{2.11}
```

($\lfloor x \rfloor$, $x$ sayısından büyük olmayan en büyük tam sayıdır.)

### Takvimden gün numarasına

İki tarih arasında kaç gün vardır? İşi zorlaştıran Şubat ayıdır. Püf noktası, yılı 1 Mart'ta başlatmaktır; artık gün böylece en sona gelir ve önceki ayları bozmaz. Yılı Mart ile Aralık arasında $y' = y$, Ocak ve Şubat'ta $y' = y - 1$ diye sayın; ayları da Mart için $m' = 0$ değerinden
Şubat için $m' = 11$ değerine kadar numaralayın.

*Yılların günleri.* Bir yıl 365 gündür. Her dört yılda bir, bir gün fazladır; her yüz yılda bir bu olmaz, ama her dört yüz yılda bir yine olur. $y'$ yıldaki gün sayısı şudur:

```math
365\,y' + \lfloor y'/4 \rfloor - \lfloor y'/100 \rfloor + \lfloor y'/400 \rfloor .
```

*Ayların günleri.* Mart'tan başlayarak uzunluklar 31, 30, 31, 30, 31, 31, 30, 31, 30, 31, 31 ve sona kalan aydır. İlk beşinin toplamı 153 gündür, sonra düzen yinelenir. Bu yüzden $m'$ ayından önceki gün sayısı yaklaşık $153m'/5$ olur. Doğru yuvarlama ise şöyledir:

```math
\left\lfloor \frac{153\,m' + 2}{5} \right\rfloor = 0, 31, 61, 92, 122, 153, 184, 214, 245, 275, 306, 337 \tag{2.12}
```

Bu değerler sırayla $m' = 0, 1, \dots, 11$ içindir.

Birkaç değeri kontrol edebilirsiniz: Haziran'dan ($m' = 3$) önce Mart, Nisan ve Mayıs gelir, toplam $31 + 30 + 31 = 92$ gün.

Ayın günü $d$ ve sıfırı 17 Kasım 1858'e getiren bir sabitle birlikte hepsi şöyle olur:

```math
\begin{aligned}
\text{MJD} ={}& 365\,y' + \lfloor y'/4 \rfloor - \lfloor y'/100 \rfloor + \lfloor y'/400 \rfloor\\
& + \left\lfloor \frac{153\,m'+2}{5} \right\rfloor + d - 678\,882 .
\end{aligned} \tag{2.13}
```

**Örnek.** 9 Nisan 2024: $y' = 2024$, $m' = 1$, $d = 9$. Yıllar $738\thinspace 760 + 506 - 20 + 5 = 739\thinspace 251$, ay 31 verir. Buna göre MJD $= 739\thinspace 251 + 31 + 9 - 678\thinspace 882 = 60\thinspace 409$ olur. 44 244 çıkarın: 16 165 gün, yani 2309 hafta 2 gün kalır. Bu,
2309 numaralı GPS haftasının 2 numaralı günüdür (pazar 0 sayılırsa salı). Öğlen, hafta saniyesi olarak $2\cdot86\thinspace 400 + 43\thinspace 200 = 216\thinspace 000$ eder.

### Yılın günü ve ondalık yıl

GNSS verilerinin dosya adlarında, 1'den 365'e ya da 366'ya kadar giden **yılın günü** (day of year) bulunur. 9 Nisan 2024, yılın $31 + 29 + 31 + 9 = 100$ numaralı günüdür. İstasyonların yavaş hareketleri için **ondalık yıl** (decimal year) kullanışlıdır; bu, yıl ile yılın geçmiş
kesrinin toplamıdır:

```math
\text{ondalık yıl} = y + \frac{\text{1 Ocak saat 0'dan beri geçen gün}}{\text{bu yılın gün sayısı}} . \tag{2.14}
```

9 Nisan 2024 öğleni $2024 + 99.5/366 = 2024.27186$ olur. 99.5 sayısına dikkat edin: 1 Ocak'ta saat 0'da yılın hiçbir bölümü geçmemiştir. Bu sayıdaki bir günlük hata, yılda 25 mm hareket eden bir istasyonun yerini yalnız 0.07 mm değiştirir; bu yüzden tanımın tam olarak nasıl yapıldığı kritik
değildir.

### Zamanı kayan noktalı sayı olarak saklamayın

Bilgisayar bir kayan noktalı (floating-point) sayıyı yaklaşık 16 anlamlı basamakla saklar. Bu bol görünür. Ama 2 460 410.0 Jülyen tarihi bunların 7 tanesini daha ondalık noktadan önce harcamıştır. O zaman gösterilebilen en küçük adım $4.7\times10^{-10}$ gün, yani 40 mikrosaniye
olur. Işık bu sürede 12 km yol alır. Modifiye Jülyen tarihi 0.6 mikrosaniye ile daha iyidir, ama yine de nanosaniyeden çok uzaktır.

İki iyi çözüm vardır: haftayı ya da günü tam sayı olarak tutup yalnız saniyeleri kayan noktalı saklamak, ya da nanosaniyeleri 64 bitlik bir tam sayıda saymak. Bu tam sayı $2^{63}$ ns'ye, yani iki yönde de 292 yıla kadar yeter ve kesindir. Böyle iki tam sayının farkı da kesindir;
saniyeye ancak fark alındıktan sonra çevrilir.

```python
from pygnsslab import gtime

def mjd_from_date(year, month, day):                                # equation (2.13)
    y, m = (year, month - 3) if month > 2 else (year - 1, month + 9)
    return 365 * y + y // 4 - y // 100 + y // 400 + (153 * m + 2) // 5 + day - 678882

mjd = mjd_from_date(2024, 4, 9)
week, day_of_week = divmod(mjd - 44244, 7)
print("MJD", mjd, "  week", week, "  seconds of week at noon", 86400 * day_of_week + 43200)

t = gtime.from_calendar(2024, 4, 9, 12)                             # the same with the software
week, sow = gtime.gps_week_sow(t)
year, doy = gtime.year_doy(t)
print("pygnsslab:", float(gtime.mjd(t)), int(week), float(sow), " day of year", int(doy))
for scale in ("UTC", "BDT", "TAI", "TT"):
    print(f"{scale:4s}", gtime.format_epoch(gtime.convert(t, "GPS", scale)))

jd = mjd + 2400000.5 + (12 * 3600 + 1e-6) / 86400                   # one microsecond after noon
back = (jd - 2400000.5 - mjd) * 86400 - 12 * 3600
print("one microsecond in a floating-point Julian date:", back * 1e6, "microseconds")
```

```text
MJD 60409   week 2309   seconds of week at noon 216000
pygnsslab: 60409.5 2309 216000.0  day of year 100
UTC  2024-04-09 11:59:42.000
BDT  2024-04-09 11:59:46.000
TAI  2024-04-09 12:00:19.000
TT   2024-04-09 12:00:51.184
one microsecond in a floating-point Julian date: 0.0 microseconds
```

Son satır, mikrosaniyenin tümüyle yok olduğunu gösteriyor.

## 2.5 Saat olarak Dünya'nın dönüşü

### Bir gün neden bir dönüş değildir?

Güneş'e bir öğlen, bir de ertesi öğlen bakın. İkisi arasında Dünya, Güneş'e göre bir kez dönmüştür: bu, 86 400 s süren **güneş günüdür**. Ama Dünya bu bir gün içinde Güneş çevresindeki yolunda da yaklaşık bir derece ilerlemiştir. Güneş'i yeniden güneye getirmek için tam bir çemberden
bir derece fazla dönmesi gerekmiştir. Demek ki yıldızlara göre tam bir dönüş daha erken tamamlanır. Buna **yıldız günü** (sidereal day) denir ([Montenbruck ve Gill, 2000][montenbruck-gill-2000], 5. bölüm).

![Güneş çevresindeki yolunun iki yerinde Dünya; tam bir dönüşten sonra Güneş'in yeniden güneye gelmesi için yaklaşık bir derece daha dönmesi gerekir](figures/ch02-sidereal.svg)

*Ok, Dünya üzerinde 1. gün öğlen olan bir yeri işaretler. Yıldızlara göre tam bir dönüşten sonra ok eski yönündedir (gri), ama Güneş henüz o yerin üzerinde değildir. Dünya'nın, Güneş çevresinde ilerlediği açı kadar daha dönmesi gerekir (açı çok abartılı çizilmiştir).*

Ne kadar erken? Dünya bir yılda Güneş'e göre 365.2422 dönüş yapar. Aynı sürede Güneş çevresindeki hareketi buna tam bir dönüş ekler: yıldızlara göre 366.2422 dönüş. Oran şöyledir:

```math
\frac{366.2422}{365.2422} = 1.0027379 , \tag{2.15}
```

Yıldız günü de $86\thinspace 400/1.0027379 = 86\thinspace 164.1$ s, yani 23 h 56 min 4.1 s olur. Dünya'nın açısal hızı şudur:

```math
\omega_E = \frac{2\pi}{86\,164.1\ \text{s}} = 7.2921\times10^{-5}\ \text{rad/s} . \tag{2.16}
```

GPS belgesindeki değer $7.2921151467\times10^{-5}$ rad/s'dir ([IS-GPS-200][is-gps-200]). Ekvatordaki bir noktayı doğuya doğru $\omega_E\cdot 6\thinspace 378\thinspace 137\ \text{m} = 465$ m/s hızla taşır.

Yıldız gününü GNSS verilerinde görebilirsiniz. Bir GPS uydusu bir yıldız gününde Dünya'nın çevresini iki kez dolanır. Yeryüzündeki izi aşağı yukarı bu süreden sonra yinelenir; bu yüzden aynı uydu dizilişi antenin üzerine her gün yaklaşık dört dakika daha erken gelir. (Gerçek yörüngeler
yıldızlardan yaklaşık dokuz saniye daha erken yinelenir, her uydu da biraz farklı; [Choi vd., 2004][choi-2004].) Yakındaki bir duvardan gelen yansımalar gibi, uyduların doğrultusuna bağlı hatalar da aynı ritimle yinelenir.

### Yıldız zamanı

Güneş'in ve Ay'ın, dönen Dünya'nın neresinin üzerinde bulunduğunu hesaplamak için başlangıç meridyeni ile uzaydaki sabit bir doğrultu arasındaki açı gerekir. Bu doğrultu ilkbahar noktasıdır (ilkbaharın başında Güneş'in bulunduğu doğrultu). Bu açıya
**Greenwich ortalama yıldız zamanı** (Greenwich mean sidereal time), kısaca GMST denir. Alışıldığı üzere zaman olarak verilir: 24 saat tam bir çemberdir. 1982 tanımı ([Aoki vd., 1982][aoki-1982]) günün UT1 ile saat 0'daki değeriyle başlar:

```math
\begin{aligned}
\text{GMST}_0 ={}& 24\,110.548\,41 + 8\,640\,184.812\,866\,T_u\\
& + 0.093\,104\,T_u^2 - 6.2\times10^{-6}\,T_u^3 ,
\end{aligned} \tag{2.17}
```

Değer saniye birimindedir; $T_u$, 1 Ocak 2000, UT1 ile saat 12'den söz konusu günün UT1 ile saat 0'ına kadar geçen Jülyen yüzyıllarının (36 525 gün) sayısıdır. Buna gece yarısından beri olan dönüş eklenir:

```math
\text{GMST} = \text{GMST}_0 + 1.002\,737\,909\,35\;\text{UT1} , \tag{2.18}
```

Burada UT1, gece yarısından beri geçen saniyedir. Bütün sayıları anlayabiliriz. Birincisi, $T_u$ değişkeninin başlangıcında GMST eksi UT1'dir: 6 h 41 min 50.5 s. İkincisi 36 525'e bölününce 236.555 s eder: yıldız zamanının her gün kazandığı 3 min 56 s. İki küçük terim, Dünya
ekseninin yavaş yön değiştirmesinden (presesyon) gelir; bunlar türetilmemiş, ölçülmüştür. (2.18) içindeki çarpan ise daha çok basamakla yazılmış (2.15) oranımızdır.

**Örnek.** 9 Nisan 2024, saat 0 için $T_u = 8864.5/36\thinspace 525 = 0.242\thinspace 696\thinspace 783$ olur ve şu bulunur:

```math
\text{GMST}_0 = 24\,110.548 + 2\,096\,945.059 + 0.005 = 2\,121\,055.613\ \text{s} .
```

Her biri 86 400 s olan 24 tam çember çıkarılınca 47 455.613 s, yani 13 h 10 min 55.6 s kalır; bu, 197.73 derecelik bir açıdır.

### UT1 ne kadar kesin gerekir?

UT1 bir milisaniye hatalıysa Dünya'nın hesaplanan yönelimi $7.29\times10^{-8}$ rad hatalı olur. Bu, ekvatorda 46 cm, bir GPS uydusunun uzaklığında 1.9 m eder. Yörüngeleri uzayda, istasyonları yerde hesaplayan herkes UT1'i bir milisaniyeden çok daha iyi bilmek zorundadır; bu değer ise ancak
ölçülebilir, uzun süre için öngörülemez. Bunu analiz merkezleri yapar ve yörüngelerini yayımlamadan önce dönen Dünya'ya dönüştürür. Bu yüzden yörüngeleri kullananın UT1 ile uğraşması gerekmez. GMST yalnız Güneş ve Ay'ın doğrultusu için gerekir; bunlar da gelgitleri ve uyduların duruşunu
belirler. Bu amaç için (2.4) eşitsizliğindeki 0.9 s'nin tamamı bile zarar vermez: Ay'ın yönünü 13.5 yay saniyesi döndürür, yaklaşık 30 cm yüksekliğindeki gelgit de milimetrenin birkaç yüzde biri kadar değişir.

## 2.6 Hareket eden saatler geri kalır

Uydulardaki saatler, kusursuz olsalar bile, yerdeki saatlerle aynı hızda işlemez. Bu teknik bir zayıflık değil, zamanın görelilik kuramıyla anlatılan bir özelliğidir ([Ashby, 2003][ashby-2003]). Ters işaretli iki etki vardır. Birincisi hızdan gelir.

### Işıktan yapılmış bir saat

Aralarında $\ell$ uzaklığı bulunan, üst üste duran iki aynadan oluşan bir saat düşünün; aynaların arasında bir ışık çakması aşağı yukarı gidip geliyor. Yanında duran bir gözlemci için tek yönlü bir yol $\Delta t_0 = \ell/c$ sürer. Şimdi saat, $v$ hızıyla yanımızdan yana doğru geçiyor
olsun. Işık yukarı çıkarken üst ayna $v\Delta t$ kadar ilerler; bu yüzden ışık bize göre eğik bir çizgi, bir dik üçgenin hipotenüsü boyunca gider. Işığın hızı her gözlemci için aynıdır: kuramın dayandığı deneysel gerçek budur. Öyleyse:

```math
(c\,\Delta t)^2 = \ell^2 + (v\,\Delta t)^2 = (c\,\Delta t_0)^2 + (v\,\Delta t)^2 .
```

$\Delta t$ için çözüyoruz:

```math
\Delta t = \frac{\Delta t_0}{\sqrt{1 - v^2/c^2}} > \Delta t_0 . \tag{2.19}
```

Hareket eden saatin daha yavaş işlediğini görürüz. Bizim saatimiz $\Delta t$ kadar ilerlerken hareket eden saat yalnız $\Delta t_0 = \Delta t\sqrt{1 - v^2/c^2}$ kadar ilerler. Işık hızının çok altındaki hızlarda $\sqrt{1-\epsilon} \approx 1 - \epsilon/2$ olur ve hareket eden
saatin bağıl frekans hatası şöyle bulunur:

```math
a_v = -\frac{v^2}{2c^2} . \tag{2.20}
```

### Bir GPS uydusu için sayı

Uydu ne kadar hızlıdır? $r$ yarıçaplı dairesel bir yörüngede merkeze doğru ivme $v^2/r$, kütle çekiminden, yani $GM/r^2$ ivmesinden doğar. Burada $GM = 3.986\thinspace 004\thinspace 418\times10^{14}\ \text{m}^3/\text{s}^2$, kütle çekim sabiti ile Dünya'nın kütlesinin
çarpımıdır ([Petit ve Luzum, 2010][petit-luzum-2010], 1. bölüm). Öyleyse:

```math
v = \sqrt{\frac{GM}{r}} . \tag{2.21}
```

$r = 26\thinspace 560$ km ile bu 3874 m/s eder ve şunu buluruz:

```math
a_v = -\frac{(3874)^2}{2\cdot(2.998\times10^8)^2} = -8.35\times10^{-11} .
```

Uydu saati bir günde (86 400 s) 7.2 mikrosaniye geri kalır. Dünya döndüğü için yerdeki saat de hareket eder. Ekvatorda hızı 465 m/s'dir ve günde 0.1 mikrosaniye geri kalır. Ekvatordaki bir saate göre uydu saati günde 7.1 mikrosaniye geri kalır.

## 2.7 Vadideki saatler geri kalır

İkinci etki kütle çekiminden gelir: bir saat çekim alanının ne kadar derinindeyse o kadar yavaş işler. Bunu Einstein'ın bir düşünce deneyiyle çıkarıyoruz.

### İvmelenen asansör

Kapalı bir kabinde bulunan hiç kimse, kabinin Dünya üzerinde mi durduğunu yoksa boş uzayda $g = 9.81\ \text{m/s}^2$ ile yukarı doğru mu ivmelendiğini söyleyemez. İkisinde de her şey yere aynı biçimde düşer. Buna **eşdeğerlik ilkesi** denir. O hâlde hesabı, kütle çekiminin olmadığı ivmelenen
kabinde yapıp sonucu aktarabiliriz.

Tabandan $H$ yükseklikteki tavanda bir lamba $f$ frekanslı ışık gönderiyor. Işığın tabana inmesi $H/c$ kadar sürer. Bu sürede taban $\Delta v = gH/c$ kadar hızlanmıştır ve ışığa *doğru* hareket etmektedir. Bir kaynağa doğru hareket eden kişi, $\Delta v/c$ oranında daha yüksek bir
frekans görür (Doppler etkisi, [6. bölüm](06-signals.md)). Bu yüzden tabandaki bir gözlemci şu frekansı ölçer:

```math
f\left(1 + \frac{gH}{c^2}\right) . \tag{2.22}
```

Eşdeğerlik ilkesi gereği aynı şey Dünya üzerinde de olur. Lambanın salınımları bir saattir. Tabandan bakınca **tavandaki saat ileri gider**; bunun oranı $gH/c^2$ olur, bir metre için $1.1\times10^{-16}$ eder. En iyi laboratuvar saatleri bunu görebilir.

### Asansörden uyduya

Uydu o kadar yüksektedir ki yol boyunca $g$ sabit değildir: $g(r) = GM/r^2$. Yolu, her birinde $g$ sabit sayılabilecek kısa $dr$ parçalarına bölüp topluyoruz. $R$ yarıçapındaki yüzeyden $r$ yarıçapındaki yörüngeye kadar toplam şudur:

```math
a_g = \int_R^r \frac{GM}{r'^2 c^2}\,dr' = \frac{GM}{c^2}\left(\frac1R - \frac1r\right) . \tag{2.23}
```

$GM/c^2 = 4.435$ mm, $R = 6371$ km ve $r = 26\thinspace 560$ km ile:

```math
a_g = 4.435\times10^{-3}\ \text{m}\cdot\left(1.5696\times10^{-7} - 3.7651\times10^{-8}\right)\ \text{m}^{-1} = 5.29\times10^{-10} .
```

Uydu saati günde 45.7 mikrosaniye ileri gider.

### İkisi birlikte

GPS uydularındaki saatler günde $45.7 - 7.1 = 38.6$ mikrosaniye ileri gider. (2.20), (2.21) ve (2.23) ile dairesel bir yörünge için toplam şöyledir:

```math
a = \frac{GM}{c^2}\left(\frac1R - \frac{3}{2r}\right) + \frac{(\omega_E R)^2}{2c^2} . \tag{2.24}
```

![Dairesel yörüngedeki bir saatin bağıl işleme hızının yüksekliğe göre değişimi, hareket hızının ve kütle çekiminin etkisine ayrılmış olarak](figures/ch02-relativity.svg)

*(2.20) ile (2.24) arasındaki eşitliklerle hesaplandı. Alçak yörüngelerde hareket hızının etkisi ağır basar ve saatler geri kalır; yaklaşık 3200 km'nin üzerinde kütle çekimi ağır basar ve saatler ileri gider.*

Sondaki küçük terim olmasaydı toplam $r = \tfrac32R$ için, yani 3186 km yükseklikte sıfır olurdu. 400 km yükseklikteki bir uzay istasyonunun saati günde 25 mikrosaniye geri kalır, bir navigasyon uydusunun saati ise yaklaşık 40 mikrosaniye ileri gider.

Dünya bir küre değildir. Kutuptaki bir saat merkeze ekvatordakinden daha yakındır, ama onunla aynı hızla dönmez. Bu iki fark birbirini götürür. Deniz düzeyindeki bütün saatler aynı hızda işler, çünkü deniz yüzeyi, kütle çekimi ile dönmenin birlikte verdiği potansiyelin her yerde
aynı olduğu bir yüzeydir. Bu potansiyelle, $W_0 = 62\thinspace 636\thinspace 856\ \text{m}^2/\text{s}^2$ ([Petit ve Luzum, 2010][petit-luzum-2010]), (2.24) formülünün daha kesin biçimi elde edilir:

```math
a = \frac{1}{c^2}\left(W_0 - \frac{3\,GM}{2r}\right) . \tag{2.25}
```

GPS için sonuç $4.465\times10^{-10}$ olur. Mühendisler sorunu fırlatmadan önce çözmüştür. Saatler, yerde tam bu kadar yavaş işleyecek biçimde yapılır: 10.23 MHz yerine 10.229 999 995 43 MHz üretirler ([IS-GPS-200][is-gps-200]). Yörüngedeyken, yerdeki bir gözlemciye tam 10.23 MHz
üretiyormuş gibi görünürler.

```python
C, GM, W0 = 299792458.0, 3.986004418e14, 62636856.0
R, OMEGA = 6371000.0, 7.2921151467e-5
day = 86400e6                                                    # microseconds per day
orbits = {"400 km": 6.771e6, "GLONASS": 25.510e6, "GPS": 26.560e6, "BeiDou MEO": 27.906e6,
          "Galileo": 29.600e6, "geostationary": 42.164e6}
print("orbit         radius [km]  speed [m/s]   effect per day [microseconds]:")
print("                                         velocity    gravity       sum")
for name, r in orbits.items():
    v = np.sqrt(GM / r)
    slow = (-(v ** 2) + (OMEGA * 6378137.0) ** 2) / (2 * C ** 2) # relative to the equator
    fast = GM / C ** 2 * (1 / R - 1 / r)
    total = slow + fast
    print(f"{name:14s} {r / 1e3:9.0f}  {v:11.0f} {day * slow:11.1f} {day * fast:10.1f} {day * total:9.1f}")
a = (W0 - 1.5 * GM / 26.560e6) / C ** 2
print(f"GPS with the potential at sea level: {a:.4e}, {day * a:.2f} microseconds per day,")
print(f"clock set to {10.23e6 * (1 - a):.5f} Hz")
```

```text
orbit         radius [km]  speed [m/s]   effect per day [microseconds]:
                                         velocity    gravity       sum
400 km              6771         7673       -28.2        3.6     -24.6
GLONASS            25510         3953        -7.4       45.1      37.7
GPS                26560         3874        -7.1       45.7      38.6
BeiDou MEO         27906         3779        -6.8       46.4      39.7
Galileo            29600         3670        -6.4       47.2      40.8
geostationary      42164         3075        -4.4       51.1      46.6
GPS with the potential at sea level: 4.4646e-10, 38.57 microseconds per day,
clock set to 10229999.99543 Hz
```

### Yörünge bir çember değildir

Fabrika ayarı, planlanan büyüklükteki dairesel bir yörünge için doğrudur. Gerçek yörüngeler hafifçe eliptiktir. Uydu Dünya'ya yakınken çekim alanının daha derinindedir *ve* daha hızlıdır; ikisi de saatini yavaşlatır. Dünya'dan uzaktayken bunun tersi olur. Bu yüzden saat hatası her
dolanımda bir kez ileri geri salınır. [7. bölüm](07-orbits.md) şu formülü çıkarıyor:

```math
\Delta t_{\text{rel}} = -\frac{2\,\sqrt{GM\,a_{\text{orb}}}}{c^2}\;e\,\sin E_{\text{k}} , \tag{2.26}
```

Burada $a_{\text{orb}}$ yörüngenin büyük yarı ekseni, $e$ dışmerkezliği (eccentricity), $E_{\text k}$ da eksantrik anomali denen açıdır; genliği daha basit bir yoldan alıştırma 2.7 buluyor. GPS için $e$ önündeki çarpan 2.29 mikrosaniyedir. $e = 0.01$ ile salınım $\pm23$ ns, yani
$\pm6.9$ m olur. GPS uyduları bu terimi yayınlamaz, alıcı onu hesaplamak zorundadır ([IS-GPS-200][is-gps-200]). (Yalnız GLONASS'ın saat verileri bu terimi zaten içerir.)

Göreliliğin saatte değil, sinyalin yolunda ortaya çıkan iki etkisi daha vardır: sinyal yoldayken Dünya'nın dönmesi (Sagnac etkisi, 40 m'ye kadar, [7. bölüm](07-orbits.md)) ve ışığın çekim alanında gecikmesi (Shapiro etkisi, 2 cm'ye kadar,
[8. bölüm](08-observation-equations.md)).

## 2.8 Sık yapılan hatalar ve yanlış anlamalar

* **GPS zamanı ile UTC'yi karıştırmak.** Fark 2017'den beri 18 s'dir ve yıllar boyunca sabit değildir. Kameraların ve bilgisayarların kayıt dosyaları UTC'de, ölçü dosyaları GPS zamanındadır.
* **BeiDou'nun 14 s'sini iki kez uygulamak ya da hiç uygulamamak.** Ölçü dosyalarındaki epoklar, dosya başlığında adı yazan zaman ölçeğindedir; bu normalde GPS zamanıdır. BeiDou navigasyon mesajlarındaki zamanlar BeiDou zamanındadır.
* **Yılın gününü sıfırdan saymak.** 1 Ocak yılın 1. günüdür. Ondalık yılda ise 1 Ocak, saat 0 için kesir 0'dır.
* **Hafta saniyelerinin farkını cumartesi gece yarısının iki yanından almak.** 604 790'dan 10'a kadar 20 s vardır, $-604\thinspace 780$ değil. Fark yarım haftadan büyükse 604 800 ekleyin ya da çıkarın.
* **"Görelilik düzeltmesi olmasaydı GPS konumları günde 11 km kayardı."** Bu sayı *saatler* için doğrudur: 38.6 µs çarpı $c$, 11.6 km eder. Ama hata bir sistemin bütün uydularında aynı olurdu ve bütün uydu saatlerinin ortak hatasını, kestirilen alıcı saati üstlenir. Konum daha
  ince bir yoldan zarar görürdü: uyduların yeri yanlış an için hesaplanır, bir gün sonra 38.6 µs çarpı 3.9 km/s = 15 cm, her gün 15 cm daha kaymış olurdu. Yok sayılamayacak olan, (2.26) eşitliğindeki *periyodik* terimdir, çünkü o uydudan uyduya farklıdır.
* **"Saat düzeltmeleri küçüktür, çünkü saatler iyidir."** Bu düzeltmeler bir milisaniyeyi, yani 300 km'yi bulur. Saatler, hataları *öngörülebildiği* için iyidir.

## Özet

* Saat, salınımları sayar. Bağıl frekans hatası $a$, $\Delta t$ süresi sonunda saati $a\Delta t$ kadar yanıltır. Uydular saat hatalarını $a_0 + a_1(t-t_0) + a_2(t-t_0)^2$ ile anlatır.
* 1 ns, 30 cm eder. Alıcı saatleri her epokta kestirilmelidir; uydu saatleri birkaç saat için metre düzeyinde öngörülebilir.
* TAI saf atom zamanı, UT1 Dünya'nın dönüşü, UTC ise artık saniyeler sayesinde UT1'den en çok 0.9 s ayrılan bir atom zamanıdır.
* GPST = TAI $-$ 19 s; 2017'den beri GPST $-$ UTC = 18 s. BDT = GPST $-$ 14 s. Galileo, GPST'nin saniyelerini kullanır. GLONASS, UTC'yi izler.
* Bir an, hafta ve hafta saniyesi olarak ya da MJD olarak yazılır; bilgisayarda ise nanosaniyelerin tam sayısı olarak. Kayan noktalı bir Jülyen tarihi yalnız 40 µs çözünürlük verir.
* Dünya yıldızlara göre 86 164.1 s'de bir döner. Açıyı GMST verir, (2.17) ve (2.18) eşitlikleri.
* GPS uydularındaki saatler hızları yüzünden günde 7.1 µs geri kalır, yükseklikleri yüzünden günde 45.7 µs ileri gider; ikisi birlikte günde $+38.6$ µs eder ve fabrikada düzeltilir. Yörüngenin eliptikliği buna periyodik bir terim ekler; dışmerkezlik 0.02 ise bu terim 14 m'dir ve onu
  kullanıcı düzeltmek zorundadır.

## Alıştırmalar

**2.1** Bir alıcının osilatörü $0.5\times10^{-6}$ oranında fazla hızlıdır. Bir saat sonra hatası mikrosaniye ve kilometre olarak ne kadardır? Ne kadar süre sonra bir milisaniye yanılır?

**2.2** 27 Aralık 2026, 06:30:00 UTC anını elle GPS zamanına, MJD'ye, GPS haftasına, hafta saniyesine ve yılın gününe çevirin. (2017'den beri artık saniye eklenmediğini varsayın.)

**2.3** Eski bir alıcı 10 bitlik hafta numarasını 285 olarak gösteriyor. Dosya 2024 dolayında yazılmış. O haftanın pazar günü hangi tarihtir? 2019'daki sayaç sıfırlanmasını bilmeyen bir alıcı hangi tarihi gösterir?

**2.4** G05 uydusunu bozan bir yansımayı bugün saat 10:00:00'da gözlüyorsunuz. On gün sonra onu saat kaçta beklersiniz?

**2.5** 29 600 km yarıçapındaki bir uyduda hızın ve kütle çekiminin saate etkisini (2.24) eşitliğiyle elle hesaplayın. Sonra, Dünya'nın dönüşü hesaba katılmazsa toplamın $r = \tfrac32R$ için sıfır olduğunu gösterin.

**2.6** Bir sezyum saati deniz düzeyinden 2000 m yükseklikteki bir dağa çıkarılıyor ve orada bir gün kalıyor. Geri döndüğünde kaç nanosaniye ileridedir (yolculuğu hesaba katmayın)? 2.1 kısmındaki tablonun hangi saatleri bu etkiyi gösterecek kadar iyidir?

**2.7** (zor) (2.26) eşitliğinin genliğini çembere yakın bir yörünge için çıkarın. Enerjinin korunumunu, $v^2 = GM(2/r - 1/a_{\text{orb}})$, kullanarak saatin işleme hızının kendi ortalamasından sapmasının $-\tfrac{2GM}{c^2}(1/r - 1/a_{\text{orb}})$ olduğunu gösterin.
$n = \sqrt{GM/a_{\text{orb}}^3}$ olmak üzere $1/r \approx (1 + e\cos nt)/a_{\text{orb}}$ koyun ve zaman üzerinden integral alın.

**2.8** (Bilgisayar) (2.17) ve (2.18) eşitliklerinden GMST için bir fonksiyon yazın ve 1990 ile 2030 arasından on tarih için `pygnsslab.gtime.gmst` ile karşılaştırın. GPS zamanı ile UTC'yi karıştırırsanız GMST ne kadar değişir?

Çözümler [ek D'dedir](appendix-d-solutions.md).

## Nerede kullanılıyor

* `pygnsslab.gtime`: epoklar `numpy.datetime64[ns]` türündedir, yani GPS zamanında nanosaniyeleri sayan 64 bitlik tam sayılardır. `from_calendar`, `mjd`, `gps_week_sow`, `from_gps_week`, `year_doy`, `decimal_year` ve `convert`, 2.2 ile 2.4 arasındaki kısımları uygular; `gmst` ise
  (2.17) ve (2.18) eşitliklerini. (2.18) içindeki çarpan sabit sayılır; zamanla olan çok küçük değişimi yaklaşık bir mikrosaniye eder.
* Artık saniye tablosu programın içindedir ve değiştirilebilir (`set_leap_seconds`). Artık saniyenin kendisinin, yani 23:59:60 UTC'nin, `datetime64` içinde ayrı bir gösterimi yoktur ve 00:00:00 olarak görünür.
* Dosya okuyucular BeiDou zamanını ve UTC'yi yükleme sırasında GPS zamanına çevirir. Galileo, QZSS ve NavIC zamanı GPS zamanına eşit sayılır; geriye kalan nanosaniyeler, hesap motorlarının kestirdiği inter-system bias'ların içindedir.
* `constants.F_REL`, (2.26) içindeki $-2\sqrt{GM}/c^2$ çarpanıdır; `orbits.broadcast` saat polinomunu (2.2) ve periyodik terimi uygular.
* `gmst`, PPP'de Dünya dönme parametrelerinden alınan UT1 $-$ UTC ile, bağıl konum belirlemede ise sıfır ile çağrılır; buna 2.5 kısmının sonunda verilen nedenle izin vardır.

## Okuma önerileri

* [IS-GPS-200][is-gps-200]: GPS'in saat modeli, hafta sayımı ve uydu saatlerinin frekans kaydırması.
* Petit ve Luzum (ed.) (2010): Uluslararası Dünya Dönüşü ve Referans Sistemleri Servisi'nin (International Earth Rotation and Reference Systems Service) kuralları; zaman ölçekleri, Dünya'nın dönüşü ve görelilik.
* [Aoki vd. (1982)][aoki-1982]: yıldız zamanı formülünün tanımı.
* Teunissen ve Montenbruck (ed.) (2017): el kitabının zaman, saatler ve görelilik üzerine bölümleri.

[allan-1966]: appendix-e-bibliography.md#allan-1966
[aoki-1982]: appendix-e-bibliography.md#aoki-1982
[ashby-2003]: appendix-e-bibliography.md#ashby-2003
[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[bipm-2019]: appendix-e-bibliography.md#bipm-2019
[cgpm-2022]: appendix-e-bibliography.md#cgpm-2022
[choi-2004]: appendix-e-bibliography.md#choi-2004
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[montenbruck-gill-2000]: appendix-e-bibliography.md#montenbruck-gill-2000
[navic-icd]: appendix-e-bibliography.md#navic-icd
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
