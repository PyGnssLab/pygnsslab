# 1. Uydularla konum belirleme: temel düşünce

Madeni para büyüklüğünde bir alıcı, Dünya'nın neresinde olduğunu yalnızca dinleyerek bulur. Bu nasıl mümkün olur? Neden bir alet konumu birkaç metre,
bir başkası birkaç milimetre doğrulukla verir? Bu bölüm birinci soruyu, kâğıt üzerinde denetleyebileceğiniz sayılarla eksiksiz cevaplar. İkinci soruya
genel bir bakış sunar; ayrıntılarını kitabın geri kalanı ele alır. Bu bölümü okumak için başka bir bölümü bilmek gerekmez. 1.3 kısmında vektörler,
1.5 kısmında türevler ve matrisler geçer; bunlar sizin için yeniyse [ek A](appendix-a-mathematics.md) yanınızda açık dursun.

## 1.1 Alıcının ölçtüğü şey: sinyalin yolculuk süresi

Şimşeği görür, gök gürültüsünü duyana kadar saniyeleri sayarsınız. Işık neredeyse anında gelir, ses ise saniyede yaklaşık 340 m yol alır. 6 saniye
saydıysanız şimşeğin uzaklığı şudur:

```math
6\ \text{s} \times 340\ \text{m/s} \approx 2\,000\ \text{m}
```

Böylece uzaklığı bir saatle ölçmüş oldunuz. Şerit metre germediniz, şimşeğin de sizin dinlediğinizden haberi yoktu. Yöntem için üç şey gerekir: hızı
bilinen bir sinyal, sinyalin gönderildiği an ve ulaştığı an.

Uydularla konum belirleme, bu yöntemin radyo dalgalarıyla uygulanmasıdır. Bir **GNSS** (global navigation satellite system, küresel uydu navigasyon
sistemi), hassas saatler taşıyan ve durmadan sinyal gönderen, sayıları yaklaşık 24 ile 45 arasında değişen uydulardan oluşur
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 1. bölüm). Uyduları bütün Dünya'yı çevreleyen sistemler GPS (Amerika Birleşik
Devletleri), GLONASS (Rusya), Galileo (Avrupa Birliği) ve BeiDou'dur (Çin); QZSS (Japonya) ve NavIC (Hindistan) ise bir bölgeye hizmet verir. Her
sinyal, uydudan hangi anda ayrıldığını [6. bölümde](06-signals.md) açıklanan kodlanmış bir biçimde bildirir. Alıcı da sinyalin ne zaman ulaştığını
kaydeder. İki an arasındaki fark yolculuk süresidir; onu $\tau$ ile gösteriyoruz. Bu süreyi sinyalin hızıyla çarparsak

```math
\rho = c\,\tau \tag{1.1}
```

uydu ile alıcı arasındaki uzaklığı buluruz. Radyo dalgaları ışık hızıyla yayılır ([Petit ve Luzum, 2010][petit-luzum-2010], 1. bölüm); bu hız
boşlukta tam olarak $c$ = 299 792 458 m/s'dir.

İşi zorlaştıran, ışığın hızıdır. GPS uyduları Dünya'nın merkezinden yaklaşık 26 560 km uzaktadır, yani yerden yaklaşık 20 200 km yüksektedir
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 7. bölüm). Sinyal tam tepemizdeki bir uydudan 67 milisaniyede, ufuktaki bir uydudan
86 milisaniyede gelir. Uzaklığı bir metreye kadar bilmek için yolculuk süresini şu kadar iyi bilmemiz gerekir:

```math
\frac{1\ \text{m}}{299\,792\,458\ \text{m/s}} = 3.3\times10^{-9}\ \text{s},
```

yani 3.3 nanosaniye. Aşağıdaki küçük tabloyu ezberlemeye değer, çünkü bu alanda süreler ve uzaklıklar aynı büyüklükmüş gibi kullanılır.

| süre | adı | ışık hızıyla alınan yol |
|---|---|---|
| 1 s | saniye | 299 792 km, neredeyse Ay'a kadar |
| $10^{-3}$ s | milisaniye | 300 km |
| $10^{-6}$ s | mikrosaniye | 300 m |
| $10^{-9}$ s | nanosaniye | 30 cm |
| $10^{-12}$ s | pikosaniye | 0.3 mm |

Alıcının neyi *ölçmediğine* de dikkat edin. Açı ölçmez; basit anteni, sinyalin hangi yönden geldiğini ayırt edemez. Hiçbir şey göndermez. Uydu da
kendisini kimin dinlediğini bilmez, bu yüzden kullanıcı sayısının sınırı yoktur.

## 1.2 Uzaklıklardan konuma: düzlemde çemberler

Tek bir uzaklık nerede olduğumuzu söylemez. Nerede olabileceğimizi söyler: vericiye bu uzaklıkta bulunan bütün noktalarda. Düzlemde, örneğin bir
harita üzerinde, bu noktalar bir çember oluşturur.

İki verici iki çember verir, iki çember de iki noktada kesişir. Bu noktaları hesaplayabiliriz. A vericisi haritanın başlangıç noktasında, B vericisi
onun 14 km doğusunda, $(14, 0)$ noktasında dursun. A'ya uzaklığı 15 km, B'ye uzaklığı 13 km ölçüyoruz. Konumumuz $(x, y)$ şu denklemleri sağlar:

```math
\begin{aligned}
x^2 + y^2 &= 15^2 = 225,\\
(x-14)^2 + y^2 &= 13^2 = 169.
\end{aligned} \tag{1.2}
```

İki denklemde de kareler var, ama denklemlerin farkında kare kalmaz. İkinci denklemden birinciyi çıkarıyoruz:

```math
(x-14)^2 - x^2 = -28x + 196 = 169 - 225 = -56
\quad\Rightarrow\quad x = \frac{196+56}{28} = 9 .
```

O zaman birinci denklem $y^2 = 225 - 81 = 144$ verir; demek ki $y = 12$ ya da $y = -12$ olur. $(9, 12)$ ve $(9, -12)$ noktaları, A ile B'den geçen
doğrunun iki yanında simetrik durur. Bu iki uzaklıkla yapılacak hiçbir hesap, bu noktalardan hangisinde olduğumuza karar veremez. Başka bir bilgiye
ihtiyacımız var: üçüncü bir vericiye ya da doğrunun kuzeyinde olduğumuz bilgisine.

![A ve B vericilerinin çevresindeki iki çember iki noktada kesişir; üçüncü bir çember bunlardan birini seçer](figures/ch01-circles.svg)

*Düzlemde konum belirleme. A ve B vericilerine olan uzaklıklar, birbirinin ayna görüntüsü olan iki olasılık bırakır. A ile B'den geçen doğrunun
üzerinde bulunmayan üçüncü bir C vericisine olan uzaklık, bunlardan birini seçer.*

Bu örnekte, kitabın sonuna kadar geçerli kalacak iki ders var. Birincisi: **konum, bir denklem sisteminin çözümüdür** ve ölçülen her uzaklık bir
denklem verir. İkincisi: böyle iki denklemin farkı, denklemlerin kendisinden daha basittir. Denklemleri birbirinden çok sık çıkaracağız.

## 1.3 Uzayda küreler

Uzayda, bir uyduya aynı uzaklıkta bulunan bütün noktalar bir küre oluşturur. Kürenin merkezi uydudur. Uydunun konumunu biliniyor sayıyoruz; bu konumun
hesaplandığı verileri uydular kendileri gönderir ([7. bölüm](07-orbits.md)). Uydu $\mathbf r^s = (X^s, Y^s, Z^s)$ noktasında, alıcı da
$\mathbf r_r = (x, y, z)$ noktasındaysa üç boyutlu Pisagor teoremi şunu söyler:

```math
\rho^s = \lVert \mathbf r^s - \mathbf r_r \rVert = \sqrt{(X^s-x)^2 + (Y^s-y)^2 + (Z^s-z)^2} . \tag{1.3}
```

İki küre, birbirine değen iki sabun baloncuğu gibi, bir çember boyunca kesişir. Üçüncü küre bu çemberi iki noktada keser. Demek ki üç uzaklık iki
çözüm verir ve bu çözümler, düzlemdeki gibi, birbirinin ayna görüntüsüdür. Bu kez ayna, üç uydudan geçen düzlemdir.

Yeryüzündeki bir kullanıcı için iki çözümün bulunması sorun değildir. Uydular çok yukarımızdadır, üçünden geçen düzlem de öyle. Ayna görüntümüz bu
düzlemin öbür tarafında, uzayın derinliklerindedir. Aşağıdaki satırlar bu görüntünün yerini hesaplar. Koordinatlar kilometre cinsindendir ve Dünya'nın
merkezinden sayılır; yeryüzü bu merkezden yaklaşık 6370 km uzaktadır. Uydu konumları uydurulmuştur ama gerçekçidir.

```python
import numpy as np

receiver = np.array([4075.580, 931.854, 4801.568])     # a point on the ground in Bavaria [km]
satellites = np.array([[15600.0,  7540.0, 20140.0],
                       [18760.0,  2750.0, 18610.0],
                       [17610.0, 14630.0, 13480.0]])
normal = np.cross(satellites[1] - satellites[0], satellites[2] - satellites[0])
normal /= np.linalg.norm(normal)                       # unit vector perpendicular to the plane
mirror = receiver - 2.0 * np.dot(receiver - satellites[0], normal) * normal

for name, point in [("receiver", receiver), ("mirror image", mirror)]:
    ranges = np.linalg.norm(satellites - point, axis=1)
    print(f"{name:13s} distances {np.round(ranges, 3)} km")
    print(f"{'':13s} {np.linalg.norm(point):.0f} km from the centre of the Earth")
```

```text
receiver      distances [20291.558 20238.84  21121.906] km
              6367 km from the centre of the Earth
mirror image  distances [20291.558 20238.84  21121.906] km
              45283 km from the centre of the Earth
```

İki noktanın üç uyduya uzaklıkları tamamen aynıdır, ama yalnızca biri Dünya'nın üzerindedir.

Öyleyse üç uydu yetmelidir. Uygulamada ise yetmez ve bunun nedeni saattir.

## 1.4 Saat sorunu

### Yalnızca dinlemek neden yetmez

Yolculuk süresi, iki *farklı* saatten okunan iki değerin farkıdır: sinyal gönderilirken uydunun saati, sinyal ulaşınca alıcının saati okunur. Alıcının
saati saniyenin binde biri kadar ileriyse bütün yolculuk süreleri saniyenin binde biri kadar, bütün uzaklıklar da 300 km fazla görünür. Alıcıdaki
kuvars saat, kol saatinizdekinin akrabasıdır; ondan yalnızca on kat kadar iyidir. Her saniye yaklaşık bir mikrosaniye ileri gider ya da geri kalır; bu
da 300 m demektir.

Bunu aşmanın bir yolu var. Radar bir darbe gönderir ve yankısını bekler. Gönderme ve ulaşma anları *aynı* saatten okunur, saatin hatası da fark
alınınca yok olur. Ama bu iki yönlü yöntemde kullanıcının 20 000 km öteden duyulacak güçte sinyal göndermesi, uydunun da her kullanıcıya ayrı ayrı
cevap vermesi gerekir. GNSS tek yönlüdür: saat sorununu baştan kabul eder ve onu hesapla çözer.

### Pseudorange

Sinyalin gerçek gönderilme anı $t^s_{\text{gerçek}}$, gerçek alınma anı $t_{r,\text{gerçek}}$ olsun. Saatler gerçek zamanı göstermez. Uydu saati $dt^s$
kadar, alıcı saati $dt_r$ kadar ileridedir; bu yüzden saatlerin gösterdiği değerler şunlardır:

```math
t^s = t^s_{\text{gerçek}} + dt^s, \qquad t_r = t_{r,\text{gerçek}} + dt_r . \tag{1.4}
```

Alıcı yalnızca okunan bu iki değerin farkını alabilir. Bu farkın $c$ ile çarpımına **pseudorange**, yani "sözde uzaklık" denir
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 19. bölüm):

```math
\begin{aligned}
P^s = c\,(t_r - t^s) &= c\,(t_{r,\text{gerçek}} - t^s_{\text{gerçek}}) + c\,dt_r - c\,dt^s\\
 &= \rho^s + c\,dt_r - c\,dt^s .
\end{aligned} \tag{1.5}
```

Kitabın en önemli denklemi budur. Sonraki bütün bölümler ona yeni terimler ekler ama yapısını hiç değiştirmez: uzaklık, artı alıcı saati, eksi uydu
saati.

İki saat terimi farklı biçimde ele alınır. Uydular atom saati taşır. Bu saatler o kadar düzgün çalışır ki hataları öngörülebilir; bu öngörü, uyduların
gönderdiği mesajın bir parçasıdır. Demek ki $dt^s$ biliniyor. Alıcı saat hatası $dt_r$ ise bilinmez ve saniyeden saniyeye değişir. Ama bizi kurtaran
bir özelliği vardır: belirli bir anda (bundan sonra buna **epok** (epoch) diyeceğiz) **bütün uydular için aynıdır**, çünkü tek bir alıcı saati vardır.
Böylece yalnızca bir bilinmeyen daha eklenir. Dört bilinmeyenimiz var: $x$, $y$, $z$ ve $dt_r$. Bunun için dört denklem, yani dört uydu gerekir.

### Düz bir yolda örnek

Saat hatası içeren en basit örnek tek boyutludur. Uzunluğu $\ell$ olan bir yolun iki ucunda birer verici bulunsun: A 0 noktasında, B $\ell$
noktasında. Bilinmeyen bir $x$ noktasındaki araba iki vericiyi de dinler. Alıcı saat hatasını metre cinsinden, yani $c\thinspace dt_r$ olarak yazarsak
(1.5) denklemi şöyle olur:

```math
P_A = x + c\,dt_r, \qquad P_B = (\ell - x) + c\,dt_r . \tag{1.6}
```

İki denklemin farkında saat, toplamında ise konum bulunmaz:

```math
x = \frac{P_A - P_B + \ell}{2}, \qquad c\,dt_r = \frac{P_A + P_B - \ell}{2} . \tag{1.7}
```

Yol 10 km uzunluğunda, ölçüler de 304 km ve 302 km olsun; ikisi de yolun boyundan çok daha büyük. O zaman $x = (304 - 302 + 10)/2 = 6$ km, saat hatası
da $(304 + 302 - 10)/2 = 298$ km, yani $298/299\thinspace 792 = 0.994$ milisaniye olur. Her ölçü 298 km hatalı olduğu halde konum doğrudur. Bu arada
saat de doğru zamana ayarlanmış olur: her GNSS alıcısı aynı zamanda hassas bir saattir.

Şimdi iki vericiyi de aynı uca koyalım: A 0 noktasında, B ise $-5$ km'de olsun. O zaman $P_A = x + c\thinspace dt_r$ ve
$P_B = x + 5 + c\thinspace dt_r$ olur. Nerede olursak olalım aradaki fark hep 5 km'dir. İki denklem aynı şeyi söyler ve konum saatten ayrılamaz.
**Uydu sayısı tek başına yetmez; uyduların farklı yönlerde de bulunması gerekir.** Bunun her GNSS kullanıcısını ilgilendiren bir sonucu vardır:
uyduları yalnızca *üstümüzde* görürüz, altımızda hiçbir zaman göremeyiz, çünkü arada Dünya vardır. Bu yüzden yükseklikteki bir hata ile saatteki bir
hata birbirine benzer ve yükseklik, yatay konumdan daha kötü belirlenir; fark genellikle iki üç kattır.

### Düzlemdeki resim

Düzlemde üç bilinmeyen ($x$, $y$ ve saat) vardır ve üç verici gerekir. Alıcı üç çember çizer; hepsi gerekenden aynı miktarda büyüktür. Bu yüzden ortak
bir noktadan geçmezler. Şimdi üç yarıçapı da aynı miktarda kısaltalım ve çemberleri tek noktada buluşturan miktarı arayalım: bu miktar saat hatasıdır,
buluşma noktası da konumdur.

![Solda: hepsi aynı miktarda fazla büyük olan üç çember tek noktada buluşmaz. Sağda: ortak miktar çıkarılınca buluşurlar](figures/ch01-clock.svg)

*Sayılar 1.5 kısmındaki örneğe aittir; 1, 2 ve 3, üç vericinin çevresindeki çemberlerin parçalarını gösterir. Solda: ölçülen pseudorange'ler;
çemberler aralarında bir üçgen bırakır. Sağda: üç yarıçap da aynı miktarda, 3 km kısaltılmıştır; bu, 10 mikrosaniyelik bir saat hatasına karşılık
gelir. Çemberler yalnızca bu değerde tek noktada buluşur.*

## 1.5 Küçük bir örneğin tam çözümü

### Denklemler doğrusal değil

Şimdi şekildeki örneği baştan sona çözüyoruz. Kullandığımız yöntem, gerçek alıcıların ve bütün programların kullandığı yöntemdir
([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 2. bölüm); gerçekte yalnızca uydu sayısı daha çoktur ve bir boyut daha vardır.

Üç verici yerleri bilinen noktalarda duruyor (koordinatlar kilometre cinsinden) ve üç pseudorange ölçüyoruz:

| verici | $X^s$ | $Y^s$ | pseudorange $P^s$ |
|---|---:|---:|---:|
| 1 | $-15$ | 20 | 27.042 |
| 2 | 0 | 20 | 20.117 |
| 3 | 16 | 12 | 19.643 |

Vericilerin saatleri doğrudur, yani $dt^s = 0$. Bilinmeyenler $x$, $y$ ve $q$ olsun; burada $q = c\thinspace dt_r$, kilometre cinsinden saat hatasının
kısaltmasıdır. Denklemler şöyledir:

```math
P^s = \sqrt{(X^s-x)^2 + (Y^s-y)^2} + q, \qquad s = 1, 2, 3. \tag{1.8}
```

Karekök yüzünden bu denklemler doğrusal değildir ve doğrudan $x$ için çözülemez.

Çıkış yolu Isaac Newton'un bir fikridir. Kötü de olsa bir tahminle başlayın. Tahminin yakınında eğri fonksiyonların yerine düz olanları koyun; onların
denklemlerini çözebiliriz. Çözüm tam doğru değildir ama tahminden daha iyidir. Bu çözümü yeni tahmin olarak alın ve işlemi yineleyin.

### Tahminin yakınındaki düz fonksiyon

Alıcıyı doğuya doğru küçük bir miktar, $\Delta x$ kadar kaydırırsak $\rho = \sqrt{(X^s-x)^2 + (Y^s-y)^2}$ uzaklığı nasıl değişir? Bunu türev söyler.
Zincir kuralıyla ([ek A](appendix-a-mathematics.md)) şunu buluruz:

```math
\begin{aligned}
\frac{\partial \rho}{\partial x} &= \frac{1}{2\rho}\cdot 2\,(X^s-x)\cdot(-1) = -\frac{X^s-x}{\rho} = -u_x ,\\
\frac{\partial \rho}{\partial y} &= -\frac{Y^s-y}{\rho} = -u_y .
\end{aligned} \tag{1.9}
```

Burada $\mathbf u = (u_x, u_y)$, alıcıdan vericiye doğru uzanan, boyu bir olan vektördür. Formül sezgimizle uyuşur. Vericiye doğru dümdüz bir metre
gidersek uzaklık bir metre kısalır. Buna dik yönde gidersek uzaklık başlangıçta değişmez.

Tahminimiz $(x_0, y_0, q_0)$, ondan hesaplanan uzaklık $\rho_0$, küçük düzeltmeler de $\Delta x, \Delta y, \Delta q$ olsun. Pseudorange yaklaşık
olarak şuna eşittir:

```math
P \approx \rho_0 + q_0 - u_x\,\Delta x - u_y\,\Delta y + \Delta q . \tag{1.10}
```

Bilinen her şey sol tarafa geçer. Gözlediğimiz değerden, tahmin ettiğimiz yerde gözlememiz gereken değeri çıkarınca şunu elde ederiz:

```math
\Delta P = P - (\rho_0 + q_0) = -u_x\,\Delta x - u_y\,\Delta y + \Delta q . \tag{1.11}
```

Bu, düzeltmeler için doğrusal bir denklemdir ve her verici için bir tane yazılır.

### Elle yapılan ilk adım

Başlangıç noktasında olduğumuzu ve saatimizin kusursuz olduğunu tahmin ediyoruz: $x_0 = y_0 = q_0 = 0$. O zaman vericilere uzaklıklar şöyledir:

```math
\sqrt{15^2+20^2} = 25, \qquad 20, \qquad \sqrt{16^2+12^2} = 20,
```

birim vektörler de sırasıyla $(-15/25, 20/25) = (-0.6, 0.8)$, $(0, 1)$ ve $(0.8, 0.6)$ olur. Gözlenen eksi hesaplanan değerler $27.042 - 25 = 2.042$,
$0.117$ ve $-0.357$ çıkar. (1.11) denklemi şu hale gelir:

```math
\begin{aligned}
 0.6\,\Delta x - 0.8\,\Delta y + \Delta q &= \phantom{-}2.042 &&(\text{I})\\
 -1.0\,\Delta y + \Delta q &= \phantom{-}0.117 &&(\text{II})\\
 -0.8\,\Delta x - 0.6\,\Delta y + \Delta q &= -0.357 &&(\text{III})
\end{aligned} \tag{1.12}
```

Fark almak, daha önce olduğu gibi, saati yok eder:

```math
\begin{aligned}
\text{I} - \text{II}: \quad & \phantom{-}0.6\,\Delta x + 0.2\,\Delta y = 1.925\\
\text{III} - \text{II}: \quad & -0.8\,\Delta x + 0.4\,\Delta y = -0.474
\end{aligned}
```

Birincinin iki katından ikinciyi çıkarınca $2.0 \Delta x = 4.324$, yani $\Delta x = 2.162$ elde ederiz. Ardından
$\Delta y = (1.925 - 0.6\cdot 2.162)/0.2 = 3.139$ ve (II) denkleminden $\Delta q = 0.117 + 3.139 = 3.256$ bulunur. Yeni tahminimiz, 3.256 km saat
hatasıyla $(2.162, 3.139)$ noktasıdır.

### Sonraki adımlar

Şimdi hesabı yeni tahminden başlayarak, yeni uzaklıklar ve yeni birim vektörlerle yineliyoruz. Bunu bizim için Python yapıyor. `A` matrisinde (1.11)
denkleminin katsayıları bulunur; her satır bir vericiye aittir.

```python
transmitters = np.array([[-15.0, 20.0], [0.0, 20.0], [16.0, 12.0]])
P = np.array([27.042, 20.117, 19.643])

x = np.zeros(3)                                    # guess: x, y, clock error q [km]
print("step      x         y         q     largest misfit")
for step in range(4):
    d = transmitters - x[:2]                       # vectors from the receiver to the transmitters
    rho = np.linalg.norm(d, axis=1)
    dP = P - (rho + x[2])                          # observed minus computed
    print(f"{step:3d} {x[0]:10.6f} {x[1]:9.6f} {x[2]:9.6f}    {np.abs(dP).max():.1e} km")
    A = np.column_stack([-d / rho[:, None], np.ones(3)])
    x = x + np.linalg.solve(A, dP)
```

```text
step      x         y         q     largest misfit
  0   0.000000  0.000000  0.000000    2.0e+00 km
  1   2.162000  3.139000  3.256000    2.7e-01 km
  2   2.001035  3.000058  3.000613    9.3e-04 km
  3   2.000551  3.001003  3.000689    3.4e-08 km
```

Üç adımdan sonra uyumsuzluk milimetrenin onda birinin altına iner. Pseudorange'ler tam metreye yuvarlandığı için kalan küçük fark bir yana, çözüm
$(2, 3)$ noktası ve $q = 3$ km'dir. Saat hatası $3\ \text{km}/c = 10$ mikrosaniyedir.

Son sütun, gözlenen ile hesaplanan değerler arasındaki en büyük farkı gösterir. Bu uyumsuzluk her adımda aynı oranda küçülmez; gittikçe daha hızlı
küçülür, çünkü bir adımdan sonraki hata, önceki hatanın *karesiyle* orantılıdır. Bunun nedenini [ek A](appendix-a-mathematics.md) gösterir.

### Bilinmeyenlerden çok denklem

Gerçek ölçülerde hata vardır ve genellikle gerekenden çok uydu görünür, bugün çoğu zaman 30 veya daha fazla. O zaman bütün denklemlere tam uyan bir
nokta yoktur. Biz de en iyi uyan noktayı alırız: uyumsuzlukların karelerinin toplamını olabildiğince küçük yapan noktayı. Bu, **en küçük kareler**
(least squares) yöntemidir ve [4. bölümün](04-least-squares.md) konusudur. Programda yalnızca bir satır değişir: bilinmeyen sayısı kadar denklem
isteyen `solve` yerine normal denklemlerin çözümü gelir. Normal denklemler şöyledir:

```math
(\mathbf A^\top \mathbf A)\,\Delta\mathbf x = \mathbf A^\top \Delta\mathbf P . \tag{1.13}
```

Şimdi aynı hesabın tamamını üç boyutta ve altı uyduyla yapıyoruz. Alıcı olabilecek en kötü tahminden, Dünya'nın merkezinden başlar; saati bir
milisaniye hatalıdır ve her pseudorange'de standart sapması 1 m olan rastgele bir hata vardır.

```python
rng = np.random.default_rng(1)
sats = 1e3 * np.array([[15600.0, 7540.0, 20140.0], [18760.0, 2750.0, 18610.0],
                       [17610.0, 14630.0, 13480.0], [21130.0, -13950.0, 8110.0],
                       [2170.0, 20590.0, 16640.0], [-3580.0, -12210.0, 23310.0]])
truth = np.array([4075580.0, 931854.0, 4801568.0])
c = 299792458.0
P = np.linalg.norm(sats - truth, axis=1) + c * 1e-3 + rng.normal(0.0, 1.0, 6)

x = np.zeros(4)
print("step   moved by [m]   distance from the truth [m]")
for step in range(7):
    d = sats - x[:3]
    rho = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / rho[:, None], np.ones(6)])
    dx = np.linalg.solve(A.T @ A, A.T @ (P - rho - x[3]))
    x = x + dx
    print(f"{step + 1:3d} {np.linalg.norm(dx[:3]):14.4f} {np.linalg.norm(x[:3] - truth):17.4f}")
print(f"clock error {x[3] / c * 1e3:.9f} ms")
```

```text
step   moved by [m]   distance from the truth [m]
  1   7829518.4828      1465763.1028
  2   1399726.1588        66392.8629
  3     66256.8590          136.1770
  4       137.8178            2.1572
  5         0.0006            2.1577
  6         0.0000            2.1577
  7         0.0000            2.1577
clock error 0.999997260 ms
```

Beş adım bizi Dünya'nın merkezinden aradığımız konuma götürür. Geriye kalan birkaç metrelik hata yöntemden değil, pseudorange'lerin hatalarından
gelir; adım sayısını artırmak onu azaltmaz.

Uydularla konum belirleme, yukarıdaki hesabın *ta kendisidir*. Kitabın bundan sonrası, (1.5) ile verilen pseudorange'i daha eksiksiz yazmak ve ölçüyü
daha hassas yapmak içindir.

## 1.6 İyi ve kötü geometri

Aynı ölçü hatası, konumda küçük bir hataya da büyük bir hataya da yol açabilir. Bu, uyduların hangi yönlerde bulunduğuna bağlıdır. Düzlemde bunu hem
görebilir hem de hesaplayabiliriz.

İki verici alalım; alıcıdan $\mathbf u_1$ ve $\mathbf u_2$ yönlerinde görünsünler, aralarındaki açı $\gamma$ olsun, saat de kusursuz olsun. (1.11)
denklemine göre uzaklıklardaki $\varepsilon_1$ ve $\varepsilon_2$ hataları konumu $\Delta\mathbf x$ kadar kaydırır. Bu kayma şu denklemi sağlar:

```math
\begin{pmatrix} -\mathbf u_1^\top \\ -\mathbf u_2^\top \end{pmatrix} \Delta\mathbf x = \mathbf A\,\Delta\mathbf x = \begin{pmatrix} \varepsilon_1 \\ \varepsilon_2 \end{pmatrix} .
```

İki hatanın da standart sapması $\sigma$ olsun ve hatalar birbirinden bağımsız olsun. O zaman konumun kovaryans matrisi
$\sigma^2(\mathbf A^\top\mathbf A)^{-1}$ olur (bu, [ek A](appendix-a-mathematics.md) içindeki (A.37) denkleminin $\mathbf B=\mathbf A^{-1}$ için
yazılmış halidir). Bu matrisin iki köşegen elemanının toplamı, hesaplanan konum ile gerçek konum arasındaki uzaklığın karesinin ortalamasıdır. Bir
$2\times2$ matrisin tersinin izi, matrisin izinin determinantına bölümüne eşittir. $\mathbf A^\top\mathbf A$ matrisinin izi, $\mathbf A$ matrisinin
bütün elemanlarının kareleri toplamıdır; birim vektörlerin boyu bir olduğu için bu toplam 2 eder. $\mathbf A$ matrisinin determinantı $\pm\sin\gamma$,
yani birim vektörlerin arasındaki paralelkenarın alanıdır. Çarpımın determinantı determinantların çarpımı olduğundan $\mathbf A^\top\mathbf A$
matrisinin determinantı $\sin^2\gamma$ eder. Bunları birleştirince şunu buluruz:

```math
\sigma_{\text{konum}} = \sigma\,\sqrt{\frac{2}{\sin^2\gamma}} = \frac{\sqrt 2}{\lvert\sin\gamma\rvert}\,\sigma . \tag{1.14}
```

Bu çarpan dik açıda 1.4, 30 derecede 2.8, 10 derecede 8.1 olur; iki verici aynı yöndeyse sonsuzdur. Çarpana *dilution of precision*, kısaca DOP denir
([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 11. bölüm). [13. bölüm](13-single-point-positioning.md) onu uydular için ve saatle birlikte ele
alır.

![İki halka çifti; halkaların dik açıyla kesiştiği yerde ortak alan küçük, küçük bir açıyla kesiştiği yerde uzundur](figures/ch01-geometry.svg)

*Her uzaklık ancak bir hata payıyla bilinir; bu yüzden elimizde bir çizgi değil, bir halka vardır. Konum, iki halkanın ortak alanında (turuncu) bir
yerdedir. Solda: vericilerin yönleri arasında 90 derece fark var. Sağda: 20 derece fark var; halkaların genişliği aynıdır ama ortak alan uzundur.*

## 1.7 Uzaklıkları ne bozar

(1.5) denklemi fazla basittir. Sinyal atmosferden geçer, uydu tam olarak sandığımız yerde değildir, sinyal yoldayken Dünya döner. Bu etkilerin her
biri denkleme eklenen bir terimdir ve her birinin kendi bölümü vardır. Tablo bunları, ölçülen uzaklığa yaptıkları etkinin büyüklüğüyle birlikte
sıralar. Değerler yaygın büyüklük mertebeleridir, kesin sınır değildir ([Kouba, 2015][kouba-2015];
[Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 6. ve 19. bölümler). *Hassas ürün* (precise product), bir analiz merkezinin dünya
çapındaki bir istasyon ağının verilerinden sonradan hesapladığı yörüngeleri veya saatleri içeren dosyadır ([Johnston vd., 2017][johnston-2017]).

| etki | büyüklüğü | ele alındığı bölüm |
|---|---|---|
| alıcı saati | en çok 1 ms, 300 km | her zaman kestirilir, bu bölüm ve [13](13-single-point-positioning.md) |
| uydu saati, düzeltilmemiş | en çok 1 ms, 300 km | [2](02-time.md), [7](07-orbits.md) |
| uydu saati, uydunun gönderdiği düzeltmeden sonra | yaklaşık 1 m | [7](07-orbits.md) |
| uydu saati, hassas ürün | yaklaşık 2 cm | [7](07-orbits.md), [15](15-precise-point-positioning.md) |
| uydu konumu, uydunun mesajından | 1 ile 2 m arası | [7](07-orbits.md) |
| uydu konumu, hassas ürün | 2 ile 3 cm arası | [7](07-orbits.md) |
| yolculuk süresi içinde Dünya'nın dönmesi | en çok 40 m | [7](07-orbits.md) |
| görelilik: eliptik yörünge | yaklaşık 15 m'ye kadar | [2](02-time.md), [7](07-orbits.md) |
| görelilik: kütle çekim alanındaki yol | en çok 2 cm | [8](08-observation-equations.md) |
| iyonosfer (60 ile 1000 km arası yükseklikte, elektrik yüklü) | tepeden gelen sinyalde 1 ile 15 m arası, ufka yakın en çok üç katı | [10](10-ionosphere.md) |
| troposfer (soluduğumuz hava) | tepeden gelen sinyalde 2.3 m, 5 derece yükseklik açısında yaklaşık 25 m | [9](09-troposphere.md) |
| uydu ve alıcının elektroniğindeki gecikmeler (kod bias'ları) | en çok 10 m | [8](08-observation-equations.md) |
| antenler: elektriksel merkez mekanik merkezle aynı değildir | alıcıda en çok 15 cm, uyduda 0.5 ile 3 m arası | [11](11-antennas.md) |
| antenlerin bakış doğrultusu çevresinde dönmesi (phase wind-up) | en çok birkaç desimetre, yalnızca fazda | [11](11-antennas.md) |
| yansımalar (multipath) | kod: metrelere kadar; faz: yaklaşık 5 cm'ye kadar | [11](11-antennas.md) |
| katı Yer gelgiti | en çok 30 veya 40 cm | [12](12-tides.md) |
| okyanus gelgitlerinin değişen ağırlığı altında yer kabuğunun hareketi | kıyıda birkaç santimetre | [12](12-tides.md) |
| alıcının gürültüsü | kod: yaklaşık 30 cm; faz: 2 ile 3 mm arası | [6](06-signals.md) |
| bilinmeyen tam dalga sayısı (ambiguity) | yalnızca fazda, yaklaşık 20 cm'nin katları | [8](08-observation-equations.md), [17](17-integer-ambiguities.md) |

Son iki satır biraz açıklama ister, çünkü yüksek doğruluğun anahtarı onlardır. Alıcı iki tür ölçü yapar. **Kod** ölçüsü, buraya kadar anlattığımız
pseudorange'dir: tek anlamlıdır ama gürültüsü desimetreler düzeyindedir. **Faz** ölçüsü ise sinyali taşıyan dalgayı izler. Dalga yaklaşık 19 cm
uzunluğundadır ve alıcı onun fazını bir çevrimin yüzde biri, yani 2 mm hassasiyetle ölçebilir. Ama bütün dalgalar birbirine benzer. Alıcı bir dalganın
hangi noktasında olduğunu görür, hangi dalgada olduğunu göremez. Faz, üzerindeki rakamları silinmiş çok hassas bir cetveldir: milimetre çizgileri
yerindedir, tam metreler eksiktir. Eksik olan sayı bir tam sayıdır (integer) ve ona **ambiguity** denir. Bu kitabın büyük bir kısmı bu tam sayıları
bulmakla ilgilidir.

## 1.8 Yöntemler bu hatalarla nasıl baş eder

Bir hata terimiyle baş etmenin yalnızca dört yolu vardır.

1. **Modellemek.** Terimi fizikten veya tablolardan hesaplar ve çıkarırız. Katı Yer gelgiti buna örnektir: Ay'ın ve Güneş'in konumlarından bulunur.
2. **Kestirmek.** Terimi bilinmeyen sayar ve konumla birlikte belirleriz. Alıcı saati için yaptığımız buydu. Bunun bedelini ölçülerle öderiz ve bu
   yol, ancak terim koordinatlardan farklı davranıyorsa işe yarar.
3. **Yok etmek.** Ölçüleri, terim ortadan kalkacak biçimde birleştiririz. İyonosferdeki gecikme frekansa bağlıdır; bu yüzden iki frekansın uygun bir
   kombinasyonunda bu gecikme bulunmaz.
4. **Ortalamaya bırakmak.** Bu yol gürültüde işe yarar. Hep aynı kalan hatalarda işe yaramaz.

Konum belirleme yöntemlerini birbirinden ayıran, hangi terim için hangi yolu seçtikleridir.

**Single point positioning (SPP, tek noktadan mutlak konumlama)** kodu, uyduların kendi gönderdiği yörünge ve saatleri, geri kalan etkiler için de
modelleri kullanır. Tek alıcı ve tek an yeter.

**Precise point positioning (PPP, precise point positioning)** da tek alıcı kullanır. Ama hem kodla hem fazla çalışır; yörünge ve saatleri de analiz
merkezlerinin dünya çapındaki bir istasyon ağının verilerinden hesapladığı ürünlerden alır ([Zumberge vd., 1997][zumberge-1997];
[Kouba ve Héroux, 2001][kouba-heroux-2001]). Tablodaki bütün öteki etkilerin santimetre düzeyinde modellenmesi ya da kestirilmesi gerekir.
Ambiguity'ler de kestirilir ve bu zaman alır: bilinmeyenlerin birbirinden ayrılması için uyduların gökyüzünde yol alması gerekir. Ürünler uyduların
faz bias'larını da içeriyorsa ambiguity'ler tam sayıya sabitlenebilir; bu yönteme PPP-AR denir (AR: ambiguity resolution, ambiguity çözümü;
[Ge vd., 2008][ge-2008]; [Laurichesse vd., 2009][laurichesse-2009]; [Collins vd., 2010][collins-2010]).

**Bağıl konumlama** (relative positioning) yeri bilinen bir noktada ikinci bir alıcı kullanır; buna *base* istasyonu denir. Konumu aranan alıcının adı
ise, yerinden hiç kımıldamasa bile, *rover*'dır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 26. bölüm). (1.5) denklemini $r$ ve
$b$ alıcıları için aynı uyduyla yazıp birbirinden çıkaralım:

```math
P^s_r - P^s_b = (\rho^s_r - \rho^s_b) + c\,(dt_r - dt_b) . \tag{1.15}
```

Uydu saatinin hatası, büyüklüğü ne olursa olsun, ortadan kalkar. Öteki terimler tam olarak yok olmaz, ama iki sinyal neredeyse aynı yoldan gelmiştir.
Alıcıların arasında birkaç kilometre varsa atmosferdeki gecikmeler hemen hemen eşittir. Uydu konumundaki bir hata da iki uzaklığı neredeyse aynı
miktarda değiştirir. Konumda kalan etki, yaklaşık olarak bu hatanın, alıcılar arasındaki uzaklığın uyduya olan uzaklığa oranıyla çarpımıdır
([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 26. bölüm). Uydu konumu 2 m hatalıysa ve alıcıların arası 10 km ise bu etki
$2\ \text{m}\times 10/20\thinspace 000 = 1$ mm olur. Yöntemin bedeli ikinci alıcıdır; üstelik koordinatlar ancak base istasyonununkiler kadar iyidir.

**Ağ RTK'sı** (network RTK; RTK, real-time kinematic sözünün kısaltmasıdır ve hareketli bir alıcının bağıl konumunu anında belirlemek demektir)
kullanıcıyı birkaç referans istasyonuyla çevreler ve kalan hataları bunların arasında enterpole eder ([Wübbena vd., 2001][wubbena-2001];
[Landau vd., 2002][landau-2002]). Böylece en yakın istasyona olan uzaklığın önemi azalır.

| | tek nokta (SPP) | PPP | PPP-AR | baz | ağ RTK'sı |
|---|---|---|---|---|---|
| gereken alıcı | 1 | 1 | 1 | 2 | 1 + ağ |
| ölçüler | kod | kod + faz | kod + faz | kod + faz | kod + faz |
| uydu saati | mesajdan | hassas ürün | faz bias'larını içeren hassas ürün | farkta yok olur | farkta yok olur |
| uydu konumu | mesajdan | hassas ürün | hassas ürün | mesaj yeterlidir | mesaj yeterlidir |
| iyonosfer | model veya iki frekans | iki frekans veya kestirim | iki frekans veya kestirim | farkta yok olur veya kestirilir | enterpole edilir |
| troposfer | model | model + kestirim | model + kestirim | farkta yok olur veya kestirilir | enterpole edilir |
| ambiguity'ler | yok | gerçel sayı olarak kestirilir | tam sayı | tam sayı | tam sayı |
| sonucun çerçevesi | yörüngelerin çerçevesi | yörüngelerin çerçevesi | yörüngelerin çerçevesi | base istasyonunun çerçevesi | ağın çerçevesi |
| bölüm | [13](13-single-point-positioning.md) | [15](15-precise-point-positioning.md), [16](16-uncombined-ppp.md) | [19](19-ppp-ar.md) | [18](18-baselines.md) | [21](21-network-rtk.md) |

## 1.9 Ne kadar doğru, ne kadar hızlı?

Aşağıdaki sayılar, koordinatları birkaç milimetreye kadar bilinen sabit istasyonlarda pygnsslab ile ölçülmüştür. Doğu, kuzey ve yukarı yönlerindeki
karesel ortalama hatalardır (RMS); yazılımın README dosyasından ve tek frekansla konum belirleme üzerine yaptığı çalışmadan alınmıştır. Gökyüzünü
engelsiz gören iyi alıcılar için geçerlidir.

| yöntem | bir konum için kullanılan veri | doğu | kuzey | yukarı |
|---|---|---:|---:|---:|
| tek frekansın kodu, iyonosfer haritadan | tek an | 0.47 m | 0.61 m | 1.50 m |
| tek frekansla PPP, hareketsiz | 24 saat | 24 mm | 25 mm | 61 mm |
| PPP, ambiguity'ler gerçel sayı, hareketsiz | 1 saat | 17.8 mm | 7.4 mm | 19.1 mm |
| PPP-AR, hareketsiz | 30 dakika | 4.0 mm | 4.0 mm | 15.3 mm |
| PPP-AR, hareketsiz | 1 saat | 3.4 mm | 3.2 mm | 13.0 mm |
| PPP-AR, hareketsiz | 24 saat | 0.6 mm | 1.0 mm | 5.1 mm |
| 1.6 m ile 9.6 km arası bazlar, ambiguity'ler çözülmüş, her epokta yeni bir konum | tek an | 1.3 ile 8.6 mm arası | 1.8 ile 6.4 mm arası | 3.2 ile 18.2 mm arası |

İki frekanslı PPP satırları GPS ve Galileo çözümleridir. 30 dakikalık satır, tam sayıların bulunabildiği oturumları içerir; bunlar bütün oturumların
%96'sıdır. Son satırdaki "tek an" gerçeğin tamamı değildir: ambiguity'lerin daha önce bulunmuş olması gerekir. İstasyonlar hareket ediyormuş gibi
işlendiğinde ve her saat sıfırdan başlandığında PPP-AR, tam sayı ambiguity'lerle ilk konumunu 10 dakika sonra verdi (medyan, GPS ve Galileo; yalnız
GPS ile 23 dakika). İstasyonları birbirinden 23 ila 136 km uzakta olan bir ağda, ağ RTK'sı yönteme göre 2.5 ila 5.5 dakikaya ihtiyaç duydu; sonrasında
yatayda 1.0 cm, yükseklikte 2 cm doğruluk elde edildi. Ama öğle saatlerinde iyonosfer fazla düzensizdi ve yöntem güvenilir değildi. Kısa bazlarda tam
sayılar çoğu zaman ilk andan itibaren bilinir.

![Statik PPP'nin RMS hatalarının oturum uzunluğuna göre değişimi, float ve tam sayı ambiguity'lerle](figures/ch01-accuracy-time.svg)

*pygnsslab ile ölçülmüştür: 2024-04-09 günü sekiz istasyonda PPP, GPS ve Galileo, farklı uzunlukta oturumlar. Yatay değer doğu ile kuzeyi birleştirir.
Tam sayı ambiguity'ler en çok kısa oturumlarda ve yatay konumda işe yarar.*

Tabloda üç düzen göze çarpar ve bunlar kitap boyunca yeniden karşımıza çıkar. Birincisi, faz koddan yaklaşık yüz kat daha iyidir. İkincisi, yükseklik,
1.4 kısmında anlatılan nedenle ve troposfer yüzünden, yatay bileşenlerin her birinden çoğunlukla iki ile altı kat daha kötüdür. (Gerçel sayı
ambiguity'lerle bir saatlik oturumda doğu da neredeyse yükseklik kadar kötüdür; nedenini [15. bölüm](15-precise-point-positioning.md) açıklar.)
Üçüncüsü, zaman yardımcı olur: kısmen gürültü ortalama alınca azaldığı için, ama daha çok uydular hareket edip yeni yönler sağladığı için.

Günlük konumlar yıllar boyunca yinelenince yerin hareketini gösterir. On iki istasyonda dört yıllık PPP'den (ayda bir gün) bulunan hızlar, CODE analiz
merkezinin hızlarıyla ([Dach vd., 2026][dach-2026]) yılda 0.12, 0.24 ve 0.61 mm düzeyinde uyuştu (doğu, kuzey, yukarı; yörüngeler ve saatler
CODE'un ürünleri olduğu için bu bağımsız bir karşılaştırma değildir). Bu, kıtaların kaymasıdır ve şimşek ile gök gürültüsünün ilkesiyle ölçülmüştür.
Bunun nasıl yapıldığını [24. bölüm](24-time-series.md) gösterir.

## 1.10 Sorudan bölüme

| soru | bölüm |
|---|---|
| Zaman etiketi hangi saate göredir, artık saniye nedir? | [2 Zaman](02-time.md) |
| Koordinatlarım resmî koordinatlardan bir metre farklı. Neden? | [3 Koordinatlar ve referans çerçeveleri](03-coordinates.md) |
| Gerekenden çok ölçüyü nasıl birleştiririm, sonuç ne kadar doğru olur? | [4 En küçük kareler](04-least-squares.md) |
| Zamanla değişen bir büyüklüğü nasıl ele alırım? | [5 Filtreleme ve smoothing](05-kalman-filter.md) |
| Kod, faz ve Doppler nedir, L1 ve E5a ne demektir? | [6 Sinyaller ve ölçüler](06-signals.md) |
| Uydu nerede, saati ne gösteriyor? | [7 Uydular nerede](07-orbits.md) |
| Denklemde hangi terimler bulunmalı, ölçülerin kombinasyonları ne işe yarar? | [8 Gözlem denklemleri](08-observation-equations.md) |
| Hava sinyali nasıl geciktirir? | [9 Troposfer](09-troposphere.md), [10 İyonosfer](10-ionosphere.md) |
| Koordinatlar hangi noktaya aittir? | [11 Antenler](11-antennas.md) |
| Alıcının altındaki yer hareket eder mi? | [12 Gelgitler ve yükleme](12-tides.md), [24 Zaman serileri](24-time-series.md) |
| Tek alıcım var, metre düzeyinde konum veya hız istiyorum | [13 Tek noktadan konum belirleme](13-single-point-positioning.md) |
| Cycle slip nedir, nasıl bulunur? | [14 Veri kalitesi](14-data-quality.md) |
| Tek alıcım var, santimetre düzeyinde konum istiyorum | [15 PPP](15-precise-point-positioning.md), [19 PPP-AR](19-ppp-ar.md) |
| Alıcımda yalnızca bir frekans var | [16 Uncombined işleme](16-uncombined-ppp.md) |
| Tam sayılar nasıl bulunur, onlardan ne kadar emin olabilirim? | [17 Tam sayı ambiguity'ler](17-integer-ambiguities.md) |
| İki alıcım var | [18 Bazlar](18-baselines.md) |
| GLONASS farklı davranıyor. Neden? | [20 GLONASS](20-glonass.md) |
| Çevrem referans istasyonlarıyla dolu | [21 Ağ RTK'sı](21-network-rtk.md) |
| Çok sayıda baz ölçtüm, tek bir koordinat takımı istiyorum | [22 Ağ dengelemesi](22-network-adjustment.md) |
| Alıcı hava durumunu ölçebilir mi? | [23 Su buharı ve elektron içeriği](23-atmosphere-sounding.md) |

## 1.11 Sık karşılaşılan yanlış anlamalar

* **"Uydular benim yerimi buluyor."** Uydular yalnızca gönderir. Alıcı kendi yerini kendisi bulur.
* **"Dört uydu gerekir, çünkü uzay üç boyutludur ve bir uydu da yedektir."** Dördüncü uydu saat için gerekir. Yedek olan beşincidir: bir hatayı fark
  etmek ancak onunla mümkün olur.
* **"GNSS açı ölçer (triangulation, nirengi)."** Uzaklık ölçer. Uyduların yönleri, bilinen uydu konumlarından bulunur ve hesapta kullanılır, ama
  ölçülmez.
* **"Saat hatası, doğruluğu düşüren bir derttir."** Bedeli, epok başına bir bilinmeyendir. Yol örneğinin gösterdiği gibi, saat hatasının büyüklüğü
  konum için önemli değildir. (Çok büyük hataların dolaylı bir etkisi olur, çünkü uydular milisaniyede 4 m yol alır; milimetre düzeyi için ölçü
  zamanının bir mikrosaniyeden daha iyi bilinmesi gerekir. Kestirilen saat hatası bunu sağlar.)
* **Hassasiyet (precision) ile doğruluk (accuracy) aynı şey değildir.** Yinelenen konumlar birbirini milimetresine kadar tutabilir, ama hepsi birden
  bir desimetre yanlış olabilir; örneğin anten, programın varsaydığından başka tiptedir. Konumların saçılımı böyle hataları göstermez.

## Özet

* Uzaklık, sinyalin yolculuk süresinden bulunur: $\rho = c\tau$. Bir nanosaniye 30 cm'ye karşılık gelir.
* Ölçülen bir uzaklık, konumu düzlemde bir çemberle, uzayda bir küreyle sınırlar. Konum, her uydu için bir denklem içeren bir denklem sisteminin
  çözümüdür.
* Alıcı, içinde saat hataları bulunan pseudorange'leri ölçer: $P^s = \rho^s + c\thinspace dt_r - c\thinspace dt^s$, (1.5) denklemi.
* Alıcı saat hatası belirli bir anda bütün uydular için aynıdır. Dördüncü bilinmeyen odur, bu yüzden dört uydu gerekir.
* Denklemler, bir tahminin yakınında doğrusallaştırılıp işlem yinelenerek çözülür. Katsayılar, uyduya yönelen birim vektörün eksi işaretli bileşenleri
  ve saat için 1'dir, (1.11) denklemi.
* Geometri ölçü hatasını bir çarpanla büyütür; düzlemde iki verici için bu çarpan $\sqrt2/\lvert\sin\gamma\rvert$ olur. Yükseklik yatay konumdan daha
  zayıf belirlenir, çünkü altımızda görünen uydu yoktur.
* Hatalar modellenir, kestirilir, yok edilir veya ortalamaya bırakılır. Yöntemler, hangi hata için hangi yolu seçtikleriyle birbirinden ayrılır.
* Kod tek anlamlıdır, gürültüsü desimetreler düzeyindedir. Fazın gürültüsü milimetreler düzeyindedir, ama içinde bilinmeyen bir tam sayı kadar dalga
  vardır.

## Alıştırmalar

**1.1** Şimşeği görüyor ve gök gürültüsünü 8 saniye sonra duyuyorsunuz. Şimşek ne kadar uzaktaydı? Bir radyo sinyali aynı sürede ne kadar yol alır?

**1.2** Bir alıcı yolculuk sürelerini 10 nanosaniye çözünürlükle ölçüyor. Bundan uzaklıkta ne kadar hata doğar? 1 mm için nasıl bir çözünürlük
gerekir?

**1.3** A vericisi $(0, 0)$, B vericisi $(21, 0)$ noktasında duruyor. A'ya uzaklık 10 km, B'ye uzaklık 17 km'dir (saatler kusursuzdur). Olası iki
konumu da hesaplayın. $(0, 20)$ noktasındaki üçüncü bir C vericisi 13.42 km uzaktadır. Hangi konum doğrudur?

**1.4** İki ucunda birer verici bulunan 20 km'lik bir yolda (1.6 denklemi) 157 km ve 161 km ölçüyorsunuz. Neredesiniz, saatiniz kaç mikrosaniye
hatalı?

**1.5** 1.5 kısmındaki elle yapılan hesabı sürdürün: $(2.162, 3.139, 3.256)$ tahmininden başlayarak ikinci adımı hesaplayın. Sonucu programın
çıktısıyla karşılaştırın.

**1.6** Düzlemde üç verici için, $\mathbf u_1, \mathbf u_2, \mathbf u_3$ birim vektörlerinin uçları tek bir doğru üzerindeyse (1.11) denkleminden
konumun belirlenemeyeceğini gösterin. Bu durum neden ancak vericilerin ikisi aynı yöndeyse ortaya çıkabilir? Uzayda dört uydu için buna karşılık gelen
koşul nedir?

**1.7** (Bilgisayar) Altı uydulu programı değiştirin: (a) saat hatasına $10^{-6}$ s ekleyin; konum değişiyor mu? (b) yalnızca bir pseudorange'e 10 m
ekleyin; konum hatası ne kadar olur, uyumsuzlukların karelerinin toplamı bir şeylerin yanlış olduğunu ele verir mi? (c) yalnızca ilk dört uyduyu
kullanın ve (b) şıkkını yineleyin.

**1.8** (Bilgisayar) Altı uydu ve 1 m gürültüyle 1000 konumu simüle edin. $x$, $y$ ve $z$ değerlerinin ve Dünya'nın merkezine olan uzaklığın standart
sapmalarını hesaplayın; bu uzaklık neredeyse yükseklik demektir. Sonuncusunu, ona dik iki yöndeki saçılımla karşılaştırın.

Çözümler [ek D](appendix-d-solutions.md) içindedir.

## Nerede kullanılıyor

1.5 kısmındaki hesap, `pygnsslab.positioning.spp` içindeki `spp` fonksiyonudur: eksi işaretli birim vektörler, her uydu sisteminin saati için
birlerden oluşan bir sütun, ağırlıklar ve konumdaki değişim 0.1 mm'nin altına inene kadar yineleme. Koordinatları ve zamanları `coords` ile `gtime`
sağlar.

Paket bu kitabın sırasını izler:

| paketin parçası | içeriği | bölümler |
|---|---|---|
| `constants`, `gtime`, `coords`, `frames` | sabitler, zaman, koordinatlar, referans çerçeveleri | 2, 3 |
| `io`, `download` | dosya okuma, veri ve ürün indirme | 6, 7 |
| `orbits`, `models` | uydular, atmosfer, antenler, gelgitler | 7 ile 12 arası |
| `preprocess` | cycle slip'ler, saat atlamaları, kalite | 14 |
| `positioning` | hesap motorları: `spp`, `ppp`, `ppp_uc`, `relative`, `network`, `adjustment` | 13, 15 ile 22 arası |
| `atmosphere`, `timeseries` | su buharı, elektron içeriği, istasyon hareketi | 23, 24 |

Bunları `pipeline` birbirine bağlar: bir istasyon adı ve tarih alır, ölçüleri ve ürünleri indirir, okur ve hesap motorunu çağırır. Örnek:
`pipeline.ppp_auto("WTZR", "2024-04-09")`.

## Okuma önerileri

* Teunissen ve Montenbruck (ed.) (2017): bu kitabın bütün konularını derinlemesine ele alan el kitabı.
* Kaplan ve Hegarty (ed.) (2017): mühendis gözüyle sistemler, sinyaller ve alıcılar.
* [Zumberge vd. (1997)][zumberge-1997]: precise point positioning yöntemini ortaya koyan makale.
* [Kouba ve Héroux (2001)][kouba-heroux-2001]: International GNSS Service ürünleriyle PPP ve bunun için gereken düzeltmeler.
* [Johnston vd. (2017)][johnston-2017]: hassas konum belirlemenin dayandığı istasyon ağı ve ürünler.

[collins-2010]: appendix-e-bibliography.md#collins-2010
[dach-2026]: appendix-e-bibliography.md#dach-2026
[ge-2008]: appendix-e-bibliography.md#ge-2008
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kouba-heroux-2001]: appendix-e-bibliography.md#kouba-heroux-2001
[landau-2002]: appendix-e-bibliography.md#landau-2002
[laurichesse-2009]: appendix-e-bibliography.md#laurichesse-2009
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wubbena-2001]: appendix-e-bibliography.md#wubbena-2001
[zumberge-1997]: appendix-e-bibliography.md#zumberge-1997
