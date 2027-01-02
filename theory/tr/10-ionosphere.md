# 10. İyonosfer

Yerden 60 km ile yaklaşık 1000 km yükseklik arasında Güneş'in ışınımı atomlardan elektron koparır. Bu serbest elektronlar radyo dalgalarının hızını
değiştirir. GNSS sinyallerinde etkisi birkaç metre, bazen 50 m'den fazladır. Bu bölüm,
etkinin nasıl doğduğunu, faz öne alınırken kodun neden geciktiğini, iki frekansın bunun neredeyse hepsini nasıl yok ettiğini, geriye ne kaldığını ve
tek frekanslı bir alıcının ne yapabileceğini anlatır.

Bölüm, [6. bölümdeki](06-signals.md) sinyallere ve [8. bölümdeki](08-observation-equations.md) kombinasyonlara dayanır. Elektron içeriğinin GNSS ile nasıl *ölçüldüğü*
[23. bölümün](23-atmosphere-sounding.md) konusudur.

Bazı harflerin burada ikinci bir anlamı vardır. 10.1 kısmında $I$ güneş ışığının şiddeti, $n$ atomların yoğunluğu, $z$ bir yüksekliktir; 10.3 kısmından başlayarak $n$ kırılma indisi,
10.5 kısmından başlayarak $I$ her zamanki gibi iyonosfer gecikmesidir. 10.3 ve 10.7 kısımlarında $E$ elektrik alanının şiddeti, 10.10 kısmından başlayarak uydunun yükseklik açısıdır. $\omega$ wind-up değil, açısal frekanstır. $N_e$ elektron yoğunluğudur.

## 10.1 İyonosfer nedir

Yerin çok yukarısında hava o kadar incedir ki, atomundan bir kez ayrılmış bir elektron uzun süre yeni bir eş bulamaz. Bu yüzden atomların
bir kısmı iyonlaşmış kalır. İki süreç yarışır:

* **Üretim.** Güneş'in morötesi ışınımı atomları iyonlaştırır. Bunun için hem ışınım hem atom gerekir.
* **Kayıp.** Elektronlar ve iyonlar karşılaşıp yeniden birleşir (rekombinasyon). İkisi de ne kadar yoğunsa bu o kadar sık olur.

Çok yukarıda ışınım çok, atom azdır. Daha aşağıda atom çoktur, ama ışınım yukarıda soğurulmuştur. Arada, üretimin en büyük olduğu bir yükseklik
vardır. Bu düşünce hesaba dökülebilir; sonuç **Chapman tabakasıdır** ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 6. bölüm).

Nötr atomların yoğunluğu $H$ ölçek yüksekliğiyle azalsın: $n(h)=n_0e^{-h/H}$. Her atom ışınımı $\sigma_a$ tesir kesitiyle soğurur. Güneş'in
zenit açısı $\chi$ olsun; o zaman ışın bir tabakayı $dh/\cos\chi$ uzunluğunda bir yolla geçer. Işının şiddeti $I$, aşağı inerken
$dI = \sigma_a n I dh/\cos\chi$ bağıntısına göre azalır. Çözüm şudur:

```math
I(h) = I_\infty\exp\left(-\frac{\sigma_a n(h) H}{\cos\chi}\right) ,
```

Türev alarak bu doğrulanabilir. Üretim hızı $n I$ ile orantılıdır. Yüksekliği, $\sigma_a nH=1$ olan $h_0$ noktasından başlayarak ve $H$ birimiyle ölçüyoruz: $z=(h-h_0)/H$. O zaman $\sigma_anH=e^{-z}$ ve üretim hızı şöyle olur:

```math
q = q_0\exp\left(1-z-\frac{e^{-z}}{\cos\chi}\right) .
```

Kayıp, elektron sayısı ile iyon sayısının çarpımıyla orantılıdır; ikisi eşit olduğundan $N_e^2$ ile orantılı olur. Burada $N_e$ elektron yoğunluğudur. Dengede üretim
kayba eşittir, dolayısıyla $N_e\propto\sqrt q$ bulunur:

```math
N_e(z) = N_0\exp\frac12\left(1-z-\frac{e^{-z}}{\cos\chi}\right) . \tag{10.1}
```

Güneş zenitteyken $N_0$ maksimumu $z=0$'dadır. Güneş alçaldıkça maksimum yukarı, $z=\ln(1/\cos\chi)$ yüksekliğine kayar ve $\sqrt{\cos\chi}$ çarpanıyla küçülür
(alıştırma 10.1).

Gerçek iyonosfer D, E ve F denen birkaç tabakadan oluşur, çünkü farklı gazlar farklı ışınımları soğurur. GNSS için belirleyici olan en üstteki F2 tabakasıdır. Maksimumu
250 ile 400 km arasındadır. Orada (10.1) denklemi bir modelden çok bir resimdir: elektronları difüzyon, rüzgârlar ve elektrik alanları hareket ettirir. Ama biçimi açıklar: altta dik
bir kenar, üstte uzun bir kuyruk.

![Yüksekliğe göre elektron yoğunluğu](figures/ch10-chapman.svg)

*$h_0=350$ km ve 60 km ölçek yüksekliği için Chapman tabakaları (10.1); Güneş zenitteyken ve zenitten 70° uzaktayken. Maksimumlar 350 ve 414 km'dedir. Eğri ile düşey eksen arasındaki alan elektron içeriğidir: 25 ve 15 TECU.*

Bir radyo sinyali için önemli olan büyüklük, yolu boyunca bulunan elektronların sayısıdır. Buna **toplam elektron içeriği** (total electron content) denir:

```math
\text{TEC} = \int N_e\,ds ,\qquad 1\ \text{TECU} = 10^{16}\ \text{elektron / m}^2 . \tag{10.2}
```

Uyduya giden eğik yol boyunca buna *slant* (eğik) TEC (STEC), düşey bir doğru boyunca *vertical* (düşey) TEC (VTEC) denir.

## 10.2 Huzursuz bir tabaka

Elektron içeriği neredeyse her şeye bağlıdır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 39. bölüm):

* **Günün saati.** Üretim gün doğumunda başlar. Maksimuma yerel saatle yaklaşık 14'te ulaşılır. Gün batımından sonra elektronlar yavaş yavaş yeniden birleşir; minimum, gün doğumundan önce gelir.
  Orta enlemlerde VTEC: gece yaklaşık 5 TECU, öğlen 20 ile 60 TECU arası.
* **Güneş etkinliği.** Morötesi ışınım, yaklaşık 11 yıllık döngüsüyle güneş lekesi sayısını izler. Minimum ile maksimum arasında VTEC 3 ile 5 kat arası değişir. 2023 ile 2026 arasındaki yıllar bir maksimuma yakındır.
* **Mevsim.** Güneş'in değişen yüksekliği ile havanın değişen bileşimi birlikte etki eder. İçerik çoğu zaman ekinokslar dolayında en büyüktür.
* **Enlem.** Maksimumun Güneş'in altında, ekvatorda olması beklenirdi. Oysa *manyetik* ekvatorun yaklaşık 15° kuzeyinde ve güneyinde iki maksimum vardır. Gündüz doğuya yönelen bir elektrik alanı,
  manyetik ekvatorda yatay olan manyetik alanla birlikte etki ederek elektronları çok yükseklere kaldırır. Oradan alan çizgileri boyunca kuzeye ve güneye doğru aşağı kayarlar. Buna **ekvatoral anomali** denir.
* **Fırtınalar.** Güneş'ten gelen parçacık bulutları Dünya'nın manyetik alanına çarptığında TEC birkaç saat içinde iki katına çıkabilir ya da yarıya inebilir; orta enlemlerde de.
* **Sintilasyon.** Gün batımından sonra manyetik ekvator yakınında, düşük yoğunluklu kabarcıklar tabakanın içinden yükselir. Yüksek enlemlerde, alan çizgileri boyunca içeri giren parçacıklar da benzer yapılar oluşturur. Yapılar birkaç yüz metre büyüklüğündeyse
  sinyali kırınıma uğratır: genlik ve faz saniyeler içinde dalgalanır. Alıcılar kilidi kaybeder, cycle slip'ler sıklaşır ([14. bölüm](14-data-quality.md)).

![Düşey elektron içeriği haritası](figures/ch10-map.svg)

*CODE'un küresel haritasından 2024-04-09 günü saat 1 UT'deki düşey elektron içeriği (tests/data). Öğle vakti 165° doğu boylamındadır; en büyük içerik iki saat ötede, 165° batı boylamında bulunur. İki maksimum, manyetik ekvatorun (beyaz çizgi, IGRF ile hesaplandı) iki yanındadır.*

## 10.3 Bir dalganın alanındaki elektron

Şimdi kırılma indisini türetiyoruz. Model basittir: dalganın salladığı serbest elektronlar; çarpışma yok, manyetik alan yok. İyonlar en az 1800 kat daha ağırdır
ve pratikte yerlerinde durur.

Dalganın, elektronun bulunduğu yerdeki elektrik alanı $E=E_0\cos\omega t$ olsun; burada $\omega=2\pi f$'dir. Yükü $-e$, kütlesi $m_e$ olan elektrona etkiyen kuvvet şu hareket denklemini verir:

```math
m_e\,\ddot x = -e\,E_0\cos\omega t \quad\Longrightarrow\quad x = \frac{e\,E_0}{m_e\,\omega^2}\cos\omega t = \frac{e}{m_e\omega^2}\,E . \tag{10.3}
```

Kuvvetin işareti alanınkinin tersi olduğu hâlde, yer değiştirme alanla aynı işaretlidir. Serbest bir cisim için bu olağandır: sola doğru en büyük kuvvetin etkidiği anda cisim en
sağdadır. Havada durum tersidir. Orada elektronlar atomlarına yaylarla bağlı gibidir; bu yayların öz frekansı dalganınkinden çok yüksektir ve elektronlar kuvveti izler. **Havanın bir dalganın fazını yavaşlatmasının, iyonosferin ise
hızlandırmasının nedeni bu işaret farkıdır.**

Yerinden kaymış bir yük bir dipol oluşturur. Birim hacimde $x$ kadar kaymış $N_e$ elektron, $P=-N_e e x$ polarizasyonunu verir. Polarizasyon ile kırılma indisi arasındaki bağıntıyı elektrodinamikten alıyoruz: $n^2=1+P/(\varepsilon_0E)$; $\varepsilon_0$ elektrik sabitidir. Buradan şu çıkar:

```math
n^2 = 1-\frac{N_e\,e^2}{\varepsilon_0m_e\,\omega^2} = 1-\frac{f_p^2}{f^2},\qquad
f_p = \frac{1}{2\pi}\sqrt{\frac{N_ee^2}{\varepsilon_0m_e}} . \tag{10.4}
```

**Plazma frekansı** $f_p$, elektronların kendi başlarına salınacağı frekanstır. $N_e=10^{12}\ \text{m}^{-3}$ için 9 MHz'dir. Bu frekansın altındaki dalgalar
yayılamaz ($n^2<0$) ve yansır; kısa dalga radyo yayını Dünya'nın çevresini böyle dolaşır. GNSS frekansları bunun 100 katından da yüksektir; bu yüzden son terim $10^{-5}$ mertebesindedir ve kökü seriye açabiliriz:

```math
n \approx 1-\frac12\frac{f_p^2}{f^2} = 1-\frac{\kappa\,N_e}{f^2},\qquad
\kappa = \frac{e^2}{8\pi^2\varepsilon_0m_e} = 40.308\ \text{m}^3\text{s}^{-2} . \tag{10.5}
```

Ünlü 40.3 sayısı yalnızca doğa sabitlerinden oluşur.

```python
import numpy as np

C = 299792458.0
q_e, m_e, eps0 = 1.602176634e-19, 9.1093837e-31, 8.8541878e-12
KAPPA = q_e**2 / (8 * np.pi**2 * eps0 * m_e)
print(f"kappa = {KAPPA:.4f} m^3/s^2, plasma frequency for 1e12 electrons per m^3: {np.sqrt(2 * KAPPA * 1e12) / 1e6:.2f} MHz")
```

```text
kappa = 40.3082 m^3/s^2, plasma frequency for 1e12 electrons per m^3: 8.98 MHz
```

## 10.4 Faz hızı ve grup hızı

(10.5)'teki kırılma indisi 1'den *küçüktür*. Demek ki dalganın tepeleri, $v_\varphi=c/n$ hızıyla, boşluktaki ışıktan daha hızlı gider. Bu, görelilik kuramıyla çelişmez. Sonsuz uzunlukta, düzenli bir dalga bilgi
taşımaz. Bir mesaj göndermek için dalgayı değiştirmek gerekir, örneğin kodun chip'leriyle. Bu değişiklik ise başka bir hızla ilerler.

Bunu, düzenli olmayan en basit sinyalde görürüz: frekansları $\omega\pm\delta\omega$, dalga sayıları $k\pm\delta k$ olan, birbirinden biraz farklı iki dalga; burada $k=2\pi/\lambda=n \omega/c$'dir. Toplamları şudur:

```math
\cos\bigl((\omega+\delta\omega)t-(k+\delta k)x\bigr)+\cos\bigl((\omega-\delta\omega)t-(k-\delta k)x\bigr)
= 2\cos(\omega t-kx)\,\cos(\delta\omega\,t-\delta k\,x) .
```

Birinci çarpan taşıyıcıdır. Tepeleri, yani $\omega t-kx=\text{sabit}$ noktaları, $v_\varphi=\omega/k=c/n$ hızıyla ilerler. İkinci çarpan zarftır, yani vuru desenidir. $\delta\omega/\delta k$ hızıyla ilerler. Limitte bu, **grup hızıdır**: $v_g=d\omega/dk$.
Onu bir **grup indisi** $n_g$ ile $c/n_g$ biçiminde yazıyor ve $k=n\omega/c$'nin türevini alıyoruz:

```math
n_g = c\,\frac{dk}{d\omega} = n+\omega\frac{dn}{d\omega} = n+f\,\frac{dn}{df} . \tag{10.6}
```

$n$, havada olduğu gibi, frekansa bağlı değilse iki indis eşittir. İyonosferde $n=1-\kappa N_ef^{-2}$ bağıntısı $f dn/df=+2\kappa N_ef^{-2}$ verir ve şu bulunur:

```math
n_g = 1+\frac{\kappa\,N_e}{f^2} . \tag{10.7}
```

1'den sapmanın büyüklüğü aynı, işareti terstir. Kod, grup hızıyla ilerler. Faz ne kadar erken varırsa kod o kadar geç varır.

![Zarf geç, taşıyıcı erken varır](figures/ch10-wave-group.svg)

*Plazma içinde uzun bir yoldan sonra bir dalga paketi (simülasyon, dispersiyon çok abartılmıştır). Zarf, boşluktakinden (kesikli) daha geç, taşıyıcının işaretlenmiş tepesi daha erken varır.*

Bunu sayısal bir deneyle denetliyoruz. Bir darbe, her biri kendi faz hızıyla ilerleyen pek çok frekanstan oluşur. $c=1$ olan birimlerle çalışıyor, taşıyıcı frekansını da 1 alıyoruz.

```python
f = 1 + np.linspace(-0.05, 0.05, 401)
amplitude = np.exp(-((f - 1) / 0.015) ** 2)
kn = 0.01                                            # kappa * N_e in these units: exaggerated
index = np.sqrt(1 - 2 * kn / f**2)
way = 1000.0
t = np.linspace(-40, 40, 8001)                       # time relative to the arrival in vacuum
phase = 2 * np.pi * (f[:, None] * (t + way) - (f * index)[:, None] * way)
envelope = np.abs((amplitude[:, None] * np.exp(1j * phase)).sum(axis=0))
print(f"arrival of the envelope {t[envelope.argmax()]:+.2f}, arrival of a crest {way * (np.sqrt(1 - 2 * kn) - 1):+.2f}, kappa N way = {kn * way:.2f}")
```

```text
arrival of the envelope +10.16, arrival of a crest -10.05, kappa N way = 10.00
```

$\pm10$'dan iki küçük sapma, açılımın yüksek mertebeden terimlerinden gelir; bunların bu kadar büyük olmasının tek nedeni örneğin abartılmış olmasıdır.

## 10.5 Gecikme ve elektron içeriği

Ölçülen uzaklık faz için $\int n ds$, kod için $\int n_g ds$'dir ([9.1 kısmı](09-troposphere.md)). (10.2) ile $f$ frekansındaki iyonosfer etkisi şöyle olur:

```math
\text{kod: } +I_f,\qquad \text{faz: } -I_f,\qquad I_f = \frac{\kappa}{f^2}\,\text{STEC} . \tag{10.8}
```

[8. bölümdeki](08-observation-equations.md) gözlem denklemlerinde $I$'nın işaretleri buradan gelir. Orada $I$ birinci frekanstaki gecikmedir; $\mu_j=(f_1/f_j)^2$ olmak üzere $\mu_jI$ da $j$ frekansındaki gecikmedir.

```python
for name, freq in (("L1/E1", 1575.42e6), ("B1I", 1561.098e6), ("E6", 1278.75e6), ("L2", 1227.60e6), ("L5/E5a", 1176.45e6)):
    per_tecu = KAPPA * 1e16 / freq**2
    print(f"{name:7s} 1 TECU = {per_tecu:.4f} m;  10 / 50 / 200 TECU = {10 * per_tecu:5.2f} / {50 * per_tecu:5.2f} / {200 * per_tecu:5.1f} m;  mu = {(1575.42e6 / freq)**2:.4f}")
```

```text
L1/E1   1 TECU = 0.1624 m;  10 / 50 / 200 TECU =  1.62 /  8.12 /  32.5 m;  mu = 1.0000
B1I     1 TECU = 0.1654 m;  10 / 50 / 200 TECU =  1.65 /  8.27 /  33.1 m;  mu = 1.0184
E6      1 TECU = 0.2465 m;  10 / 50 / 200 TECU =  2.47 / 12.33 /  49.3 m;  mu = 1.5178
L2      1 TECU = 0.2675 m;  10 / 50 / 200 TECU =  2.67 / 13.37 /  53.5 m;  mu = 1.6469
L5/E5a  1 TECU = 0.2912 m;  10 / 50 / 200 TECU =  2.91 / 14.56 /  58.2 m;  mu = 1.7933
```

Aklınızda kalsın: **1 TECU, L1'i 16 cm geciktirir.** Avrupa'da sakin bir gecede etki zenitte 1 m'dir; güneş maksimumunda ekvatorda gündüz zenitte 15 m, alçak yükseklik açılarında neredeyse bunun üç katıdır.

Faz cinsinden 1 TECU, L1'de 0.85 çevrime (cycle) karşılık gelir. Bu yüzden elektron içeriğinin bir epoktan ötekine 1 TECU değişmesini cycle slip'ten ayırt etmek zordur.

## 10.6 İki frekans onu yok eder

Gecikme $1/f^2$ ile orantılı olduğundan onu hesapla yok edebiliriz. $\tilde\rho$ iki frekansta aynı olan her şeyi içersin; $P_1=\tilde\rho+I$ ve $P_2=\tilde\rho+\mu_2I$ olur. Birinci denklemi $\mu_2$ ile çarpıp ikinciyi çıkarıyoruz:

```math
P_{IF} = \frac{\mu_2P_1-P_2}{\mu_2-1} = \frac{f_1^2P_1-f_2^2P_2}{f_1^2-f_2^2} = \tilde\rho . \tag{10.9}
```

Bu, [8. bölümdeki](08-observation-equations.md) **ionosphere-free kombinasyondur**. Faz için de geçerlidir, çünkü orada iki işaret de değişir. Bedeli, yaklaşık üç kat büyüyen gürültüdür. İki frekansın farkı gecikmenin kendisini verir:

```math
I = \frac{P_2-P_1}{\mu_2-1} . \tag{10.10}
```

GPS için $\mu_2-1=0.647$'dir. Demek ki 1 TECU, $P_2-P_1$ farkını 10.5 cm değiştirir.

İki frekans böylece uydularla konum belirlemenin en büyük tek hatasını, iyonosfer hakkında hiçbir şey bilmeden giderir. GPS'e baştan ikinci bir frekans verilmesinin nedeni de buydu. Geriye 1 cm'den az kalır. Milimetre doğruluğu için ona da bakmamız gerekir.

## 10.7 Manyetik alan: ikinci mertebeden etki

Elektronlar boş uzayda değil, Dünya'nın manyetik alanında hareket eder. Manyetik alan hareketli bir yükü saptırır; bu yüzden (10.3)'teki hareket biraz değişir. Türetmeyi alanla birlikte yineliyoruz.

Dalga $z$ doğrultusunda ilerlesin ve manyetik alanın bu doğrultudaki bileşeni $B_\parallel$ olsun. (Işına dik bileşenler ancak bir sonraki mertebede etki eder. Bunu türetmiyoruz.) GNSS sinyalleri **sağ el dairesel polarizedir**: elektrik alanının büyüklüğü sabittir ve alan, yayılma doğrultusu boyunca bakıldığında saat yönünde, yani $x$'ten $y$'ye doğru döner. İki bileşeni bir
karmaşık sayıda birleştirmek kolaylık sağlar: $E=E_x+iE_y=E_0e^{i\omega t}$; elektronun konumu için de aynısını yaparız: $\zeta=x+iy$.

Elektrona etkiyen manyetik kuvvet $-e \mathbf v\times\mathbf B$'dir. $\mathbf B=(0,0,B_\parallel)$ için vektörel çarpımın bileşenleri $(v_yB_\parallel, -v_xB_\parallel)$ olur; karmaşık sayı olarak bu $v_yB_\parallel-iv_xB_\parallel=-iB_\parallel(v_x+iv_y)=-iB_\parallel\dot\zeta$ demektir. Hareket denklemi şöyledir:

```math
m_e\ddot\zeta = -eE_0e^{i\omega t}+ieB_\parallel\dot\zeta .
```

Dalgayla birlikte dönen bir çözüm arıyoruz: $\zeta=\zeta_0e^{i\omega t}$. O zaman $\dot\zeta=i\omega\zeta$ ve $\ddot\zeta=-\omega^2\zeta$ olur:

```math
-m_e\omega^2\zeta_0 = -eE_0-eB_\parallel\omega\,\zeta_0
\quad\Longrightarrow\quad
\zeta_0 = \frac{e\,E_0}{m_e\omega^2\,(1-Y)},\qquad Y=\frac{eB_\parallel}{m_e\omega}=\frac{f_g}{f} . \tag{10.11}
```

Yeni büyüklük **jirasyon frekansıdır**, $f_g=eB_\parallel/(2\pi m_e)$; elektron bir alan çizgisinin çevresinde bu frekansla döner. Bu frekans tesla başına 28 GHz, 30 µT'lık bir alan için 0.8 MHz'dir. Yer değiştirme (10.3)'tekine göre $1/(1-Y)$ kat daha büyüktür. Türetmenin geri kalanı olduğu gibi kalır:

```math
n^2 = 1-\frac{X}{1-Y},\qquad X=\frac{f_p^2}{f^2} . \tag{10.12}
```

Bu, manyetik alan boyunca ilerleyen bir dalga için Appleton ve Hartree formülüdür. Küçük $Y$ büyüklüğüne (yaklaşık $5\times10^{-4}$) göre birinci mertebeye kadar seriye açıyoruz:

```math
n \approx 1-\frac X2(1+Y) = 1-\frac{\kappa N_e}{f^2}-\frac{\kappa N_e}{f^3}\,\frac{e\,B_\parallel}{2\pi m_e} . \tag{10.13}
```

İşte $1/f^3$ ile orantılı olan ikinci mertebeden terim. Grup indisi için yine (10.6)'yı uyguluyoruz. $n$'deki bir $-b f^{-3}$ terimi $-bf^{-3}+3bf^{-3}=+2bf^{-3}$ olur. Ölçülere etkisi şöyledir:

```math
\text{faz: } -\frac{s}{f^3},\qquad \text{kod: } +\frac{2s}{f^3},\qquad
s = \kappa\,\frac{e}{2\pi m_e}\int N_e\,\mathbf B\cdot\mathbf k\,ds . \tag{10.14}
```

$\mathbf k$, uydudan alıcıya doğru yayılma doğrultusundaki birim vektördür ve $\mathbf B\cdot\mathbf k=B_\parallel$'dir. Bu düzeltmeyi GPS'e [Bassiri ve Hajj (1993)][bassiri-hajj-1993] getirmiştir; IERS Konvansiyonları da ([Petit ve Luzum, 2010][petit-luzum-2010]) onu önerir. Üç özelliği önemlidir.

**Ionosphere-free kombinasyonda yok olmaz.** (10.9)'da $-s/f_j^3$ yazalım:

```math
\delta L_{IF} = -s\,\frac{f_1^{-1}-f_2^{-1}}{f_1^2-f_2^2} = -s\,\frac{f_2-f_1}{f_1f_2\,(f_1^2-f_2^2)} = +\frac{s}{f_1f_2(f_1+f_2)} ,\qquad
\delta P_{IF} = -\frac{2s}{f_1f_2(f_1+f_2)} . \tag{10.15}
```

**Küçüktür.** İntegrali ışın boyunca hesaplamak gerekmez, çünkü elektronların çoğu, kalınlığı 100 km mertebesinde olan bir tabakadadır. Işının tabakayı kestiği noktadaki alan alınır ve STEC ile çarpılır.

```python
GYRO = q_e / (2 * np.pi * m_e)                        # gyration frequency per tesla [Hz/T]
f1, f2 = 1575.42e6, 1227.60e6
for stec, field in ((20, 20e-6), (100, 30e-6)):
    s = KAPPA * GYRO * stec * 1e16 * field
    print(f"STEC {stec:3d} TECU, B.k = {field * 1e6:.0f} uT: phase L1 {-1000 * s / f1**3:6.2f} mm, L2 {-1000 * s / f2**3:6.2f} mm, "
          f"ionosphere-free phase {1000 * s / (f1 * f2 * (f1 + f2)):5.2f} mm, code {-2000 * s / (f1 * f2 * (f1 + f2)):6.2f} mm")
```

```text
STEC  20 TECU, B.k = 20 uT: phase L1  -1.15 mm, L2  -2.44 mm, ionosphere-free phase  0.83 mm, code  -1.67 mm
STEC 100 TECU, B.k = 30 uT: phase L1  -8.66 mm, L2 -18.30 mm, ionosphere-free phase  6.24 mm, code -12.49 mm
```

**İşareti doğrultuya bağlıdır.** Ekvator yakınında manyetik alan yataydır ve kuzeyi gösterir. Kuzey gökyüzünden gelen sinyaller güneye doğru, alana karşı ($\mathbf B\cdot\mathbf k<0$), güney gökyüzünden gelenler alan boyunca ilerler. Hata kuzeyde ve güneyde ters işaretlidir; tıpkı
istasyonun yer değiştirmesinin etkisi gibi. Bunu hiçbir saat ve hiçbir troposfer parametresi üstlenemez.

Bunu simüle ediyoruz. Alan bir **dipolün**, yani Dünya'nın merkezindeki bir çubuk mıknatısın alanı olsun; gerçek alan için iyi bir ilk yaklaşımdır. Noktaya yönelen birim vektör $\hat{\mathbf r}$, eksen boyunca birim vektör $\hat{\mathbf z}$ ise alan şöyledir:

```math
\mathbf B = B_0\left(\frac{R}{r}\right)^3\left(\hat{\mathbf z}-3(\hat{\mathbf z}\cdot\hat{\mathbf r})\,\hat{\mathbf r}\right),\qquad B_0\approx3.0\times10^{-5}\ \text T . \tag{10.16}
```

```python
def second_order_shift(latitude, vtec, n=3000):
    """Error of north, up and clock [mm] of an ionosphere-free phase solution."""
    phi, R, layer = np.radians(latitude), 6371e3, 6371e3 + 450e3
    up = np.array([np.cos(phi), 0, np.sin(phi)])
    north, east = np.array([-np.sin(phi), 0, np.cos(phi)]), np.array([0, 1.0, 0])
    s0 = np.sin(np.radians(7))
    se = s0 + (1 - s0) * (np.arange(n) + 0.5) / n                   # satellites uniform above 7 degrees
    az = np.radians(137.50776) * np.arange(n)
    ce = np.sqrt(1 - se**2)
    u = np.outer(ce * np.sin(az), east) + np.outer(ce * np.cos(az), north) + np.outer(se, up)
    point = R * up + u * (np.sqrt((R * se)**2 - R**2 + layer**2) - R * se)[:, None]
    ph = point / layer
    B = 30e-6 * (R / layer)**3 * (np.array([0, 0, 1.0]) - 3 * ph[:, 2:] * ph)
    stec = vtec * 1e16 / np.sum(u * ph, axis=1)
    s = KAPPA * GYRO * stec * np.sum(B * -u, axis=1)
    error = s / (f1 * f2 * (f1 + f2))
    A = np.column_stack([-u @ east, -u @ north, -u @ up, np.ones(n)])
    W = se**2
    x = np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * error))
    return 1000 * x[1:]

for latitude in (0, 20, 47, -47):
    print(f"latitude {latitude:4d}: north {second_order_shift(latitude, 50.0)[0]:5.1f} mm, up {second_order_shift(latitude, 50.0)[1]:5.1f} mm, clock {second_order_shift(latitude, 50.0)[2]:5.1f} mm")
```

```text
latitude    0: north   3.0 mm, up  -0.0 mm, clock  -0.0 mm
latitude   20: north   2.8 mm, up   0.3 mm, clock   2.0 mm
latitude   47: north   2.1 mm, up   0.7 mm, clock   4.4 mm
latitude  -47: north   2.1 mm, up  -0.7 mm, clock  -4.4 mm
```

50 TECU'luk bir VTEC'te ekvatordaki konum 3 mm kuzeye kayar; kayma *iki* yarımkürede de kuzeye doğrudur ve etki elektron içeriğiyle büyür. Gerçek veride bulunan da budur. pygnsslab ile on iki istasyonda dört yıl boyunca ölçülen ([kılavuz](../../docs/guide/ppp-corrections.md#second-order-effect-of-the-ionosphere)) şudur: düzeltme
yapılmazsa kuzey koordinatı, düşük enlemlerdeki dört istasyonda (Cocos Adaları, Kourou, Libreville, Port Vila) CODE'unkinden 3.0 ile 4.7 mm arası, düzeltmeyle $-0.1$ ile 2.3 mm arası farklıdır. Cocos Adaları'nda farkın TEC ile korelasyonu 0.71'den 0.04'e düşer. Öteki sekiz istasyonda
farklar daha küçüktür: düzeltme olmadan 0.3 ile 1.8 mm arası. Doğu ve yükseklik neredeyse hiç değişmez. Güneş etkinliği yıllar içinde değiştiği için ihmal edilen etki hızları da bozar; burada kuzeyde yılda 0.4 mm'ye kadar.

Avrupa'da ölçülen etki yaklaşık 1 mm'dir. Bu, simülasyonla uyuşur: orada VTEC'in gün boyunca ortalaması 15 ile 25 TECU arasındadır (studies/coordinate_series/results/north_tec.txt); böylece 50 TECU için bulunan 2.1 mm, 0.6 ile 1.0 mm arasına iner.

Burada kullanılan yörünge ve saatleri CODE bu düzeltmeyle hesaplamıştır. Bir analiz merkezi düzeltmeyi yapmazsa yörüngeleri ve uydu saatleri etkinin bir kısmını üstlenir. Buradan önemli bir kural çıkar: düzeltmeyi yalnız onunla hesaplanmış ürünlerle birlikte kullanın. Ağlara ve yörüngelere etkisini [Fritsche vd. (2005)][fritsche-2005] ve [Hernández-Pajares vd. (2007)][hernandez-pajares-2007] incelemiştir.

## 10.8 Manyetik alanın bir modeli

(10.14) için, sinyalin tabakayı kestiği noktadaki manyetik alan gerekir. Dipol yeterli değildir: gerçek alanın ekseni dönme eksenine göre yaklaşık 10° eğiktir ve Güney Atlantik üzerindeki zayıf alan gibi bölgesel anomaliler vardır.

Standart, **International Geomagnetic Reference Field** (Uluslararası Jeomanyetik Referans Alanı), IGRF'tir ([Alken vd., 2021][alken-2021]; [Beggan vd., 2026][beggan-2026]). Alanı, $\mathbf B=-\nabla V$ bağıntısını sağlayan bir $V$ potansiyeliyle tarif eder; bu potansiyel **küresel harmoniklerin** toplamıdır:

```math
V(r,\varphi,\lambda_g) = a\sum_{n=1}^{13}\left(\frac ar\right)^{n+1}\sum_{m=0}^{n}\bigl(g_n^m\cos m\lambda_g+h_n^m\sin m\lambda_g\bigr)\,P_n^m(\sin\varphi) \tag{10.17}
```

Burada $a=6371.2$ km'dir. Bu formülde ve 10.12 kısmındaki haritalarda $\varphi$ *yer merkezli* enlemdir, yani ekvator ile Dünya'nın merkezine giden doğru arasındaki açıdır. Düşünce Fourier serisininkiyle aynıdır. Bir çember üzerindeki her periyodik fonksiyon, frekansı giderek artan sinüs ve kosinüslerin toplamıdır. Bir küre üzerindeki her fonksiyon da boylamda dalga ($\cos m\lambda_g$, $\sin m\lambda_g$), enlemde belirli polinomlar olan fonksiyonların toplamıdır (bağlı Legendre fonksiyonları $P_n^m$; burada Schmidt yarı normalleştirilmiş denen ölçeklemeyle). **Derece** $n$, desenin ne kadar ince olduğunu belirler: yüzeydeki dalga boyu yaklaşık
40 000 km bölü $n$'dir. $(a/r)^{n+1}$ çarpanı, ince desenlerin, çekirdekte bulunan kaynaktan uzaklaştıkça daha hızlı sönümlendiğini söyler. Aynı fonksiyonlar [7. bölümde](07-orbits.md) çekim alanını, [9. bölümde](09-troposphere.md) mapping fonksiyonunun katsayılarını ve 10.12 kısmındaki haritaları tarif eder.

$n=1$ terimi dipoldür. En büyük katsayısı $g_1^0\approx-29\ 350$ nT'dir (2025; [Beggan vd., 2026][beggan-2026]). Eksi işareti, çubuk mıknatısın manyetik güney kutbunun kuzeyde olduğunu söyler; pusula iğnesinin kuzey ucu bu yüzden orayı gösterir. Sayısal değerler beş yılda bir verilir; arada doğrusal enterpolasyon yapılır, çünkü alan yılda 100 nT mertebesine varan miktarlarda değişir. 13. dereceye kadar 195 katsayı gerekir.

```python
from pygnsslab.models.geomagnetic import MagneticField

field = MagneticField("2024-04-09")
for latitude in (0, 47, 80):
    phi, lam = np.radians([latitude, 8.0])
    up = np.array([np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)])
    north = np.array([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)])
    B = 1e6 * field(6821e3 * up)
    dipole = 30 * (6371 / 6821)**3 * np.array([np.cos(phi), -2 * np.sin(phi)])
    print(f"latitude {latitude:2d}, longitude 8 E, 450 km: IGRF north {B @ north:5.1f}, up {B @ up:6.1f} uT; dipole north {dipole[0]:5.1f}, up {dipole[1]:6.1f} uT")
```

```text
latitude  0, longitude 8 E, 450 km: IGRF north  22.7, up   11.3 uT; dipole north  24.4, up   -0.0 uT
latitude 47, longitude 8 E, 450 km: IGRF north  17.9, up  -34.8 uT; dipole north  16.7, up  -35.8 uT
latitude 80, longitude 8 E, 450 km: IGRF north   5.2, up  -45.5 uT; dipole north   4.2, up  -48.1 uT
```

## 10.9 Geriye ne kalır

* **Üçüncü mertebe.** (10.4)'teki kökün açılımında bir sonraki terim $-X^2/8$'dir. Fazdaki etkisi $-\frac{\kappa^2}{2f^4}\int N_e^2 ds$ olur (alıştırma 10.4). 100 TECU'luk bir STEC için bu, L1'de yaklaşık 0.3 mm'dir; yalnız aşırı koşullarda 1 mm'yi geçer.
* **Bükülme.** İndis yükseklikle değiştiği için ışın eğridir, her frekansta farklı biçimde. Yol uzar ve iki sinyal farklı elektronların yanından geçer. Bu, yüksek TEC'te 10° yükseklik açısının altında önem kazanır ve orada birkaç milimetreden bir santimetreye kadar çıkar ([Petit ve Luzum, 2010][petit-luzum-2010], 9. bölüm).
* **Kırınım**, sintilasyon sırasında. Burada sinyali tek bir ışın olarak düşünmek artık geçerli değildir ve hiçbir frekans kombinasyonu yardım etmez.

## 10.10 Hacim yerine ince bir tabaka

Tek frekansta, elektron içeriği için dışarıdan bir değer gerekir. Haritalar her yükseklikteki yoğunluğu içeremez. Bu yüzden bütün elektronların, $H_I$ yüksekliğindeki (genellikle 350 ile 450 km arası) sonsuz ince bir kabukta toplandığı düşünülür. Buna **tek tabaka modeli** (single layer model) denir ([Schaer, 1999][schaer-1999]). O zaman sinyalin kabuğu kestiği belirli bir **pierce point** (delme noktası) olur; bu noktadaki $z'$ zenit açısı,
alıcıdaki $z=90^\circ-E$ zenit açısından küçüktür.

![Tek tabaka modelinin geometrisi](figures/ch10-single-layer.svg)

*Alıcı, pierce point ve Dünya'nın merkezi bir üçgen oluşturur. (Ölçekli değildir.)*

Şekildeki üçgende alıcıdaki açı $180^\circ-z$, pierce point'teki açı $z'$, merkezdeki açı $\psi$'dir. $R$ Dünya'nın yarıçapı olmak üzere sinüs teoremi $\sin z'/R=\sin(180^\circ-z)/(R+H_I)$ der; buradan şu çıkar:

```math
\sin z' = \frac{R}{R+H_I}\sin z,\qquad \psi = z-z' . \tag{10.18}
```

İnce bir tabakadan geçen eğik yol, düşey yoldan $1/\cos z'$ kat daha uzundur. İyonosferin mapping fonksiyonu budur:

```math
\text{STEC} = F(E)\cdot\text{VTEC},\qquad F(E) = \frac{1}{\cos z'} = \frac{1}{\sqrt{1-\left(\frac{R}{R+H_I}\cos E\right)^2}} . \tag{10.19}
```

Bu, troposferin (9.24) formülünün tek ve yüksek bir tabaka için yazılmış hâlidir. Tabaka çok yüksekte olduğu için $F$ ufukta bile 3'ün altında kalır.

Pierce point'in konumu için, onun Dünya'nın merkezinden görülen doğrultusunu bir vektör olarak yazıyoruz. Alıcının $\hat{\mathbf r}$ doğrultusundan $\psi$ açısı kadar $\alpha$ azimutuna gidiyoruz:

```math
\hat{\mathbf p} = \cos\psi\,\hat{\mathbf r}+\sin\psi\,(\cos\alpha\,\hat{\mathbf n}+\sin\alpha\,\hat{\mathbf e})
```

Burada $\hat{\mathbf n}$ kuzeye, $\hat{\mathbf e}$ doğuya yönelen birim vektördür. Dünya'nın ekseni boyunca bileşen enlemin sinüsüdür; $\hat{\mathbf e}$ boyunca bileşen de boylam farkını verir:

```math
\sin\varphi_p = \sin\varphi\cos\psi+\cos\varphi\sin\psi\cos\alpha,\qquad
\sin(\lambda_p-\lambda_g) = \frac{\sin\psi\,\sin\alpha}{\cos\varphi_p} . \tag{10.20}
```

20° yükseklik açısında pierce point alıcıdan neredeyse 9° uzaktadır; bu yaklaşık 950 km eder. Demek ki güneydeki bir uydu, iyonosferin bambaşka bir bölgesini "görür".

Gerçek tabaka kalındır ve elektronları maksimumun yüksekliğinde toplanmış değildir. Bu yüzden analiz merkezi CODE biraz değiştirilmiş bir fonksiyon, *değiştirilmiş tek tabaka modelini* (modified single layer model) kullanır:

```math
F(z) = \frac{1}{\sqrt{1-\left(\frac{R}{R+H_m}\sin(\alpha_mz)\right)^2}},\qquad H_m=506.7\ \text{km},\quad\alpha_m=0.9782 . \tag{10.21}
```

Bu iki sayı, fonksiyon kalın bir tabaka boyunca yapılan integralle en iyi uyuşacak biçimde seçilmiştir. [Schaer (1999)][schaer-1999] bu mapping fonksiyonlarını ayrıntılı olarak ele alır.

```python
R = 6371e3
print("elevation   pierce point at   F (450 km)   F (modified)")
for el in (90, 60, 30, 20, 10, 5):
    z = np.radians(90 - el)
    zp = np.arcsin(R / (R + 450e3) * np.sin(z))
    modified = 1 / np.sqrt(1 - (R / (R + 506.7e3) * np.sin(0.9782 * z))**2)
    print(f"{el:6d} {np.degrees(z - zp):14.1f} deg {1 / np.cos(zp):12.3f} {modified:12.3f}")
```

```text
elevation   pierce point at   F (450 km)   F (modified)
    90            0.0 deg        1.000        1.000
    60            2.2 deg        1.131        1.122
    30            6.0 deg        1.701        1.636
    20            8.6 deg        2.087        1.971
    10           13.1 deg        2.549        2.374
     5           16.5 deg        2.730        2.547
```

Tek frekanslı bütün modellerin en zayıf noktası tek tabakadır. Alçak yükseklik açılarında, tabakanın yanlış yüksekliği ya da yoğunluğun yatay gradyanı birkaç TECU'luk hatalara yol açar.

## 10.11 Klobuchar modeli

GPS uyduları, her alıcının bir gecikme hesaplayabileceği sekiz sayı yayınlar ([Klobuchar, 1987][klobuchar-1987]). Model 1970'lerin işlemcileri için tasarlanmıştır. L1'deki düşey gecikmeyi gece bir sabit, gündüz ise maksimumu yerel saatle 14'te olan bir kosinüs dalgasının yarısı olarak tarif eder. Genlik $A$ ve periyot $\Pi$ manyetik enleme bağlıdır.

Açılar **semicircle** (yarım çember) birimindedir: 1 semicircle 180°'dir. Adımlar arayüz belgesindekilerdir ([IS-GPS-200][is-gps-200]):

1. 350 km'deki bir tabaka için, alıcı ile pierce point arasında Dünya'nın merkezindeki açı. Bu, (10.18)'in bir yaklaşımıdır:

   ```math
   \psi = \frac{0.0137}{E+0.11}-0.022 . \tag{10.22}
   ```
2. Pierce point'in enlemi ve boylamı, düzlem yaklaşımıyla. Enlem $\pm0.416$ (75°) ile sınırlanır:

   ```math
   \varphi_i = \varphi+\psi\cos\alpha,\qquad \lambda_i = \lambda_g+\frac{\psi\sin\alpha}{\cos\varphi_i} .
   ```
3. Manyetik enlem. Manyetik kutup 291° doğu boylamında (1.617 semicircle), coğrafi kutuptan 11.5° (0.064) uzaktadır:

   ```math
   \varphi_m = \varphi_i+0.064\cos(\lambda_i-1.617) .
   ```
4. Pierce point'teki yerel saat, saniye cinsinden ve 86 400'e göre modulo alınarak: $t = 43\ 200 \lambda_i+t_{\text{GPS}}$.
5. Eğiklik çarpanı (slant factor), (10.19)'un bir yaklaşımı: $F=1+16 (0.53-E)^3$.
6. Yayınlanan sekiz katsayıdan, $\alpha_n$ ve $\beta_n$, genlik ve periyot:

   ```math
   A=\sum_{n=0}^{3}\alpha_n\varphi_m^n\ \ (\ge0),\qquad \Pi=\sum_{n=0}^{3}\beta_n\varphi_m^n\ \ (\ge72\,000\ \text s) .
   ```
7. Kosinüsün fazı, saat 14'te sıfır: $x = 2\pi (t-50\ 400)/\Pi$.
8. Gecikme. Kosinüsün yerine serisi konur; 5 ns (1.5 m) gece değeridir:

   ```math
   I = c\,F\left(5\times10^{-9}+A\left(1-\frac{x^2}{2}+\frac{x^4}{24}\right)\right)\ \text{koşul:}\ |x|<1.57,\qquad I = c\,F\cdot5\times10^{-9}\ \text{aksi hâlde}. \tag{10.23}
   ```

Başka bir frekans için sonuç $\mu_j$ ile çarpılır. Bir örnek hesaplayalım: Hawaii, 21.3° kuzey, 157.9° batı, 2024-04-09 günü GPS zamanıyla 1:00; uydu 40° yükseklik açısında, 210° azimutunda. Katsayılar o gün yayınlananlardır.

```python
alpha = [2.142e-08, 1.490e-08, -1.192e-07, -5.960e-08]
beta = [1.208e+05, 3.277e+04, -2.621e+05, 1.311e+05]
latitude, longitude, elevation, azimuth, seconds = 21.3 / 180, -157.9 / 180, 40 / 180, np.radians(210), 3600.0

psi = 0.0137 / (elevation + 0.11) - 0.022
lat_i = np.clip(latitude + psi * np.cos(azimuth), -0.416, 0.416)
lon_i = longitude + psi * np.sin(azimuth) / np.cos(lat_i * np.pi)
lat_m = lat_i + 0.064 * np.cos((lon_i - 1.617) * np.pi)
local = (43200 * lon_i + seconds) % 86400
F = 1 + 16 * (0.53 - elevation)**3
A = max(sum(a * lat_m**n for n, a in enumerate(alpha)), 0)
period = max(sum(b * lat_m**n for n, b in enumerate(beta)), 72000)
x = 2 * np.pi * (local - 50400) / period
delay = F * (5e-9 + (A * (1 - x**2 / 2 + x**4 / 24) if abs(x) < 1.57 else 0))
print(f"psi {180 * psi:.2f} deg, pierce point {180 * lat_i:.2f} N {180 * lon_i:.2f} E, magnetic latitude {180 * lat_m:.2f} deg")
print(f"local time {local / 3600:.2f} h, F {F:.3f}, amplitude {A * 1e9:.1f} ns, period {period / 3600:.1f} h, x {x:.3f}")
print(f"delay {delay * 1e9:.1f} ns = {C * delay:.2f} m")

from pygnsslab.models.ionosphere import klobuchar
model = lambda az, el: float(klobuchar(np.datetime64("2024-04-09T01:00"), np.radians(21.3), np.radians(-157.9), az, el, alpha, beta))
print(f"pygnsslab: {model(azimuth, np.radians(40)):.2f} m; in the zenith {model(0, np.pi / 2):.2f} m")
```

```text
psi 3.46 deg, pierce point 18.30 N -159.72 E, magnetic latitude 18.14 deg
local time 14.35 h, F 1.466, amplitude 21.6 ns, period 33.8 h, x 0.065
delay 39.0 ns = 11.70 m
pygnsslab: 11.70 m; in the zenith 7.89 m
```

Sekiz sayı iyonosferi tarif edemez. Tasarım hedefi hatanın yaklaşık yarısını gidermekti (RMS olarak; [Klobuchar, 1987][klobuchar-1987]) ve modelin yaptığı da budur. Aynı saatin küresel haritası bu yerdeki düşey gecikme için 13.1 m verir (10.12 kısmında hesaplanmıştır), Klobuchar modeli 7.9 m. Galileo daha ayrıntılı başka bir modelin (NeQuick G) parametrelerini yayınlar, BeiDou'nun da kendi modelleri vardır ([Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]); ikisi de bu kitapta ele alınmaz.

![Yerel saate göre Klobuchar modeli ve küresel harita](figures/ch10-klobuchar.svg)

*2024-04-09 günü saat 1 UT'de 21.3° kuzey paraleli boyunca L1'deki düşey gecikme: o günün katsayılarıyla Klobuchar modeli ve CODE'un küresel iyonosfer haritası.*

## 10.12 Küresel iyonosfer haritaları

Dünya'yı iki frekanslı birkaç yüz sabit istasyon kaplar (CODE haritalarında yaklaşık 300). Her biri 10 ile 30 arası uyduya giden eğik TEC'i ölçer. Analiz merkezleri bu verilerden VTEC'in **küresel iyonosfer haritalarını** (global ionosphere maps, GIM) hesaplar; genellikle her bir ya da iki saat için bir harita ([Hernández-Pajares vd., 2009][hernandez-pajares-2009]). Gözlem denklemi (10.10), (10.19) ve kod bias'larından çıkar:

```math
P_2-P_1 = (\mu_2-1)\,\frac{\kappa}{f_1^2}\,F(E)\;\text{VTEC}(\varphi_p,\lambda_p,t)+(b_{r,2}-b_{r,1})+(b^s_2-b^s_1) . \tag{10.24}
```

VTEC'in yerine küresel harmoniklerin bir toplamı konur. Bunun için Güneş'le birlikte dönen ve manyetik alana göre yönlendirilmiş bir koordinat sistemi kullanılır, çünkü iyonosfer en durağan orada görünür ([Schaer, 1999][schaer-1999]). CODE 15. derece ve mertebeye kadar gider, yani harita başına 256 katsayı kullanır. Katsayılar ve bias'lar en küçük kareler yöntemiyle, hepsi birlikte kestirilir. Denklemde sabit bir bias'ı iyonosferden ayıran tek şey, her ölçüde
farklı olan $F(E)$ çarpanıdır. Uyduların bias'ları ancak ortak bir sabit farkıyla belirlenebilir; bu yüzden toplamlarının sıfır olması koşulu konur.

Haritalar **IONEX** formatında dağıtılır ([Schaer vd., 1998][schaer-1998]): 450 km'deki bir tabaka için, enlemde 2.5° ve boylamda 5° aralıklı bir grid üzerinde, 0.1 TECU biriminde VTEC.

**Uzayda enterpolasyon**, (9.34)'teki gibi çift doğrusaldır (bilinear).

**Zamanda enterpolasyon.** İki harita arasında iyonosfer Dünya'nın üzerinde hareketsiz durmaz. Güneş'in altında kalır, Dünya ise onun altında saatte 15° döner. Bu yüzden IONEX tanımı, enterpolasyondan önce iki komşu haritayı ölçünün zamanına döndürmeyi önerir:

```math
\text{VTEC}(\varphi,\lambda_g,t) = \frac{t_2-t}{t_2-t_1}\,V_1\bigl(\varphi,\lambda_g+\omega_S(t-t_1)\bigr)+\frac{t-t_1}{t_2-t_1}\,V_2\bigl(\varphi,\lambda_g+\omega_S(t-t_2)\bigr) \tag{10.25}
```

Burada günlük dönme $\omega_S=360^\circ$ kadardır. İşaret şöyle açıklanır: $t>t_1$ anında bulunduğumuz yerin yerel saati, $t_1$ anındakinden ileridir. $t_1$ anında bu yerel saat daha *doğuda* bulunuyordu; bu yüzden boylam artırılır.

Bu daha mı iyidir? Bunu saat 0, 1 ve 2'nin gerçek haritalarıyla sınıyoruz: saat 2'nin haritasını saat 0'ınkinden, saat 1'in haritasını da iki komşusundan öngörüyoruz.

```python
from pygnsslab import io

maps = io.read_ionex("tests/data/COD0OPSFIN_20241000000_GIM_sample.INX.gz")
grid_lat = maps.lats[:, None]
weight = np.cos(np.radians(grid_lat)) * np.ones(72)                 # area of the grid cells
local_time = (1 + maps.lons[:-1] / 15) % 24

def rotated(k, hours):
    """Map k at the longitudes increased by 15 degrees per hour (3 grid steps)."""
    return np.roll(maps.tec[k][:, :-1], -int(3 * hours), axis=1)

def rms(d, where=slice(None)):
    return np.sqrt(np.sum((weight * d**2)[:, where]) / np.sum(weight[:, where]))

print(f"Hawaii at 1 h: {0.1624 * float(maps.vtec(maps.epochs[1], np.radians(21.3), np.radians(-157.9))):.1f} m of delay on L1 in the zenith")
m0, m1, m2 = (maps.tec[k][:, :-1] for k in range(3))
print(f"0 h -> 2 h:       map unchanged {rms(m0 - m2):.1f} TECU, rotated {rms(rotated(0, 2) - m2):.1f} TECU")
plain, turned = (m0 + m2) / 2 - m1, (rotated(0, 1) + rotated(2, -1)) / 2 - m1
print(f"0 h, 2 h -> 1 h:  linear {rms(plain):.1f} TECU, rotated and linear {rms(turned):.1f} TECU")
for a, b in ((4, 8), (8, 20), (20, 24)):
    k = (local_time >= a) & (local_time < b)
    print(f"   local time {a:2d} to {b} h: linear {rms(plain, k):.1f}, rotated {rms(turned, k):.1f} TECU")
```

```text
Hawaii at 1 h: 13.1 m of delay on L1 in the zenith
0 h -> 2 h:       map unchanged 9.7 TECU, rotated 8.7 TECU
0 h, 2 h -> 1 h:  linear 1.6 TECU, rotated and linear 2.9 TECU
   local time  4 to 8 h: linear 1.9, rotated 0.9 TECU
   local time  8 to 20 h: linear 1.8, rotated 1.9 TECU
   local time 20 to 24 h: linear 1.1, rotated 5.9 TECU
```

Sonuç öğreticidir. Elde yalnız bir harita varsa döndürme yardım eder. Enterpolasyonda ise, yükselen TEC'in Güneş'i izlediği sabah saatlerinde yardım eder. Gün batımından sonra zarar verir: anomalinin tepeleri, coğrafi ekvatora paralel olmayan manyetik ekvatoru izler ve gün batımından sonra bunlardan geriye kalan, Dünya'nın aynı yerinin üzerinde durur. Bir günün
bir saati genel olarak hiçbir şeyi kanıtlamaz, ama bütün günler de aynı şeyi gösterir. 2024-04-09, 2025-11-27 ve 2026-06-15 günlerinin saatlik haritalarından her ikincisi çıkarıldı ve iki komşusundan öngörüldü: hatalar döndürme olmadan 1.9, 1.6 ve 0.9 TECU (RMS), döndürmeyle 2.2, 2.1 ve 1.2 TECU, döndürmenin *yarısıyla* 1.3, 1.3 ve 0.7 TECU oldu. Demek ki iyonosfer Güneş'i izler, ama tam olarak değil; (10.25) de bir yasa değil, bir öneridir. Haritalar saat başı olursa aralık yarıya iner ve düzgün bir değişimde doğrusal enterpolasyonun hatası dört kat küçülür.

Haritaların zaman aralığının dışına (10.25) ile çıkılmamalıdır: ağırlıklar negatif ve birden büyük olur, birkaç saat sonra da sonucun hiçbir anlamı kalmaz. Kısa bir süre için, en yakın haritayı döndürerek kullanmak daha iyi bir seçimdir. Aynı üç günde, son haritanın bir saat ötesinde bunun hatası 4.3, 4.3 ve 2.5 TECU'dur (RMS); (10.25) dışarıya uzatılırsa 4.7, 4.5 ve 2.8 TECU bulunur.

**Doğruluk.** Bir harita, yüzlerce kilometre ve bir saat üzerinden bir ortalamadır. Hatası birkaç TECU'dur; ekvator yakınında, istasyonların seyrek olduğu okyanusların üzerinde ve güneş maksimumunda daha büyüktür. Haritaların bağımsız verilerle karşılaştırılmasını [Hernández-Pajares vd. (2009)][hernandez-pajares-2009] anlatır. Haritaların hatası L1'de zenitte 0.3 ile 1 m arası, alçak yükseklik açılarında bunun iki katıdır. Bir metre doğruluğunda bir konum için iyidir. Santimetreler için
harita ancak bir başlangıç değeri ya da kestirilen bir gecikme için koşul olarak iş görebilir ([16. bölüm](16-uncombined-ppp.md)). pygnsslab ile ölçülmüştür: tek frekanslı PPP'de harita, 24 saatlik oturumlarda yükseklik hatasını üçte bir oranında, 93 mm'den 61 mm RMS'e indirir (studies/single_frequency/README.md).

## 10.13 Değişim hızı: ROT ve ROTI

İki frekanstaki fazlar, elektron içeriğinin *değişimlerini* TECU'nun yüzde birkaçı hassasiyetinde ölçer. Cycle slip olmadığı sürece geçerli olan $L_1-L_2=(\mu_2-1)I+\text{sabit}$ bağıntısından **TEC değişim hızı** (rate of TEC) bulunur:

```math
\text{ROT}_k = \frac{\text{STEC}(t_k)-\text{STEC}(t_{k-1})}{t_k-t_{k-1}}\quad[\text{TECU/dk}] ,\qquad
\text{STEC} = \frac{L_1-L_2}{\kappa\,(f_2^{-2}-f_1^{-2})}+\text{sabit} . \tag{10.26}
```

Farkta ambiguity'ler ve bütün sabit bias'lar düşer. Düzgün bir ROT, uydunun hareketinden ve günlük değişimden gelir. Düzensizlikler onu dalgalandırır. Bozulmanın ölçüsü olarak [Pi vd. (1997)][pi-1997], ROT'un beş dakikalık bir penceredeki standart sapması olan **ROTI**'yi tanımlamıştır:

```math
\text{ROTI} = \sqrt{\langle\text{ROT}^2\rangle-\langle\text{ROT}\rangle^2} . \tag{10.27}
```

0.05 TECU/dk'nın altındaki değerler sakindir; 0.5'in üzerinde genellikle düzensizliklerden söz edilir ([Ma ve Maruyama, 2006][ma-maruyama-2006] ile karşılaştırın). [23. bölüm](23-atmosphere-sounding.md) bunu uygular.

## 10.14 Kime ne kadar güvenmeli

| yöntem | geriye kalan, zenit, L1 | açıklama |
|---|---|---|
| hiçbiri | 1 ile 20 m arası | |
| Klobuchar | yaklaşık yarısı | her zaman elde, dosya gerekmez |
| küresel harita | yaklaşık 0.3 ile 1 m arası | final haritalar birkaç gün sonra, öngörülenler önceden |
| 10 km arayla iki alıcının farkı | yaklaşık 1 cm, fırtınalarda desimetreler | [18. bölüm](18-baselines.md) |
| iki frekans | 1 cm'nin altında | gürültü üç kat büyük |
| iki frekans ve ikinci mertebeden etki | 1 mm'nin altında, alçak yükseklik açısında daha fazla | bir harita ve bir alan modeli gerekir |

## 10.15 Sık yapılan hatalar

* **Kod ve faz için aynı işaret.** En sık yapılan programlama hatası. Kod geç, faz erken varır.
* **Işıktan hızlı bir faz** hiçbir şeyi çiğnemez: düzenli bir dalganın fazı bilgi taşımaz.
* **"Düzgün bir ionosphere-free residual, iyonosfer etkisi yok demektir."** İkinci mertebeden terim koordinatların içinde gizlidir.
* **VTEC'i troposferin mapping fonksiyonuyla çarpmak.** $1/\sin E$, 5°'de 2.7 yerine 11.5 çarpanını verirdi.
* **Yer merkezli ya da jeodezik enlem.** Haritaların gridi yer merkezlidir. İki enlem arasındaki fark en çok 0.19°'dir; grid aralığının yanında bunun önemi azdır.
* **Bias'ları hesaba katmadan kod farkından TEC bulmak.** Bias'lar onlarca TECU tutar.

## Özet

* Güneş ışınımı serbest elektronlar oluşturur. En yoğun oldukları yükseklik 250 ile 400 km arasındadır. İçerik günün saatini, güneş döngüsünü ve manyetik alanı izler.
* Serbest elektronlar kırılma indisini düşürür: $n=1-\kappa N_e/f^2$, $\kappa=40.308\ \text{m}^3\text s^{-2}$. Faz daha hızlı, grup daha yavaştır, $n_g=n+f dn/df$.
* Kodun gecikmesi, fazın öne geçmesi: $I_f=\kappa \text{STEC}/f^2$. 1 TECU, L1'de 16.2 cm'dir.
* Ionosphere-free kombinasyon $1/f^2$ kısmını giderir. Manyetik alan fazda $+s/(f_1f_2(f_1+f_2))$ bırakır; ekvator yakınındaki konumları kuzeye kaydıran birkaç milimetre.
* Tek tabaka modeli: $\sin z'=\frac{R}{R+H_I}\sin z$, $F=1/\cos z'$.
* Klobuchar modeli sekiz sayıyla hatayı yarıya indirir. Küresel haritaların doğruluğu birkaç TECU'dur.
* ROTI, TEC değişim hızının beş dakika üzerinden standart sapmasıdır.

## Alıştırmalar

**10.1** (10.1)'deki elektron yoğunluğunun maksimumunun $z=\ln(1/\cos\chi)$'de olduğunu ve maksimumun $N_0\sqrt{\cos\chi}$ olduğunu gösterin. İkisini de $\chi=70^\circ$ için hesaplayın.

**10.2** L1'deki bir kod ölçüsü, aynı uyduya L2'deki kod ölçüsünden 6.8 m kısadır (bias'lar biliniyor ve çıkarılmış). L1'deki gecikmeyi, STEC'i ve $P_1=22\ 345\ 678.90$ m ise ionosphere-free uzaklığı hesaplayın.

**10.3** Manyetik alansız bir plazma için $n\cdot n_g=1$ bağıntısının tam olarak geçerli olduğunu doğrudan (10.4)'ten gösterin.

**10.4** (10.4)'ten üçüncü mertebeden faz etkisini, $-\frac{\kappa^2}{2f^4}\int N_e^2ds$, ve koddaki üçüncü mertebeden etkiyi türetin. $\int N_e^2ds\approx0.66 N_{\max} \text{STEC}$ ve $N_{\max}=3\times10^{12}\ \text m^{-3}$ ise STEC = 200 TECU için ikisini de L1'de tahmin edin.

**10.5** Üç frekansla, $1/f^2$ ve $1/f^3$ terimlerinden arınmış bir $\sum a_jL_j$ kombinasyonu kurulabilir. $a_1,a_2,a_3$ için üç denklemi yazın. (Bilgisayar) Bunları L1, L2, L5 için çözün ve $\sqrt{\sum a_j^2}$ gürültü çarpanını hesaplayın. Bu kombinasyon işe yarar mı?

**10.6** 450 km'deki bir tabaka için eğik TEC hangi yükseklik açısında düşey TEC'in iki katıdır? 47° kuzey, 8° doğudaki bir alıcının bu yükseklik açısında tam güneyde gördüğü bir uydunun pierce point'i nerededir?

**10.7** (Bilgisayar) 10.11 kısmındaki çözülmüş örneğe, 15° yükseklik açısıyla güneyden gelen bir ölçü ekleyin ve gecikmeleri günün bütün saatleri için hesaplayın. Model hangi yerel saatler arasında gece değerinden ayrılır?

**10.8** (Bilgisayar) 30 s aralıklı bir saatlik STEC değerlerini düzgün bir parabol olarak simüle edin ve ikinci yarısına adım başına 0.3 TECU'luk bir random walk ekleyin. ROT ve ROTI'yi hesaplayın. İki frekansta da bir çevrimlik bir cycle slip, ROTI'yi nasıl değiştirir?

## Nerede kullanılıyor

* `pygnsslab.models.ionosphere`: `klobuchar` (10.11 kısmı), `slm_mapping` (10.19), `pierce_point` (10.18, 10.20), `tec_to_delay` (10.8), `SecondOrderIonosphere` (10.14: pierce point'teki alan ve VTEC, tabakada $1/\cos z'$ mapping'i).
* `pygnsslab.models.geomagnetic.MagneticField`: 13. dereceye kadar IGRF-14 (10.17), kutuplarda tekilliği olmayan kartezyen koordinatlarda yazılmış özyineleme bağıntılarıyla.
* `pygnsslab.io.ionex.Ionex`: `vtec` (10.25), sade tek tabaka fonksiyonuyla (10.19) `slant_delay`. `pygnsslab.atmosphere.ionosphere`: `slant_factor` (10.21), `roti` (10.26, 10.27), `total_electron_content`.
* İkinci mertebeden düzeltme varsayılan olarak kapalıdır (`--second-order`). Koda ve faza, ayrıca ambiguity'ler için kullanılan kombinasyonlara uygulanır. Üçüncü mertebe ve bükülme modellenmez.
* Anomalinin manyetik enlemi ve fırtınalar hiçbir yerde modellenmez: iki frekansta buna gerek yoktur, tek frekansta ise gecikme haritanın üzerine kestirilir.

## Okuma önerileri

* [Klobuchar (1987)][klobuchar-1987]: yayınlanan model ve gerekçeleri.
* [Bassiri ve Hajj (1993)][bassiri-hajj-1993], [Petit ve Luzum (2010)][petit-luzum-2010], 9. bölüm: yüksek mertebeden etkiler. [Fritsche vd. (2005)][fritsche-2005], [Hernández-Pajares vd. (2007)][hernandez-pajares-2007]: koordinatlara ve yörüngelere etkileri.
* [Schaer (1999)][schaer-1999]: iyonosferin GPS ile haritalanması, derinlemesine. [Schaer vd. (1998)][schaer-1998]: IONEX formatı.
* [Hernández-Pajares vd. (2009)][hernandez-pajares-2009]: IGS'nin küresel haritaları ve kaliteleri.
* [Pi vd. (1997)][pi-1997]: ROTI.
* [Alken vd. (2021)][alken-2021], [Beggan vd. (2026)][beggan-2026]: manyetik alan modeli.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: el kitabı, iyonosfer ve sinyal yayılması üzerine bölümleriyle.

[alken-2021]: appendix-e-bibliography.md#alken-2021
[bassiri-hajj-1993]: appendix-e-bibliography.md#bassiri-hajj-1993
[beggan-2026]: appendix-e-bibliography.md#beggan-2026
[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[fritsche-2005]: appendix-e-bibliography.md#fritsche-2005
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[hernandez-pajares-2007]: appendix-e-bibliography.md#hernandez-pajares-2007
[hernandez-pajares-2009]: appendix-e-bibliography.md#hernandez-pajares-2009
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[klobuchar-1987]: appendix-e-bibliography.md#klobuchar-1987
[ma-maruyama-2006]: appendix-e-bibliography.md#ma-maruyama-2006
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[pi-1997]: appendix-e-bibliography.md#pi-1997
[schaer-1998]: appendix-e-bibliography.md#schaer-1998
[schaer-1999]: appendix-e-bibliography.md#schaer-1999
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
