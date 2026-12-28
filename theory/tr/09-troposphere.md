# 9. Troposfer

GNSS sinyali yolunun neredeyse tamamını boş uzayda alır. Son birkaç on kilometrede havadan geçer ve hava onu geciktirir. Bu gecikmenin
uzaklık karşılığı zenitte 2.3 m, 5° yükseklik açısında 25 m kadardır. Bu bölüm gecikmenin nedenini, hava durumu verilerinden nasıl
hesaplandığını, zenitteki gecikmenin herhangi bir doğrultuya nasıl dönüştürüldüğünü ve bir kısmının neden her zaman konumla birlikte
kestirilmesi gerektiğini anlatıyor.

Bölüm, [8. bölümdeki](08-observation-equations.md) gözlem denklemlerine, en küçük karelere
([4. bölüm](04-least-squares.md)) ve 9.11 kısmında [5. bölümdeki](05-kalman-filter.md) random walk'a dayanır.

Meteoroloji ile jeodezi aynı harfleri farklı şeyler için kullanır. Bu bölümde $N$ refraktivitedir (ambiguity değil), $P$ ve $e$ hPa cinsinden
basınçlardır (kod ölçüsü değil), 9.2 ile 9.9 arasındaki kısımlarda $T$ kelvin cinsinden mutlak sıcaklıktır. Zenit gecikmeleri ZHD, ZWD ve ZTD ile gösterilir (hidrostatik, ıslak, toplam).

## 9.1 Hava sinyali neden geciktirir

Elektromanyetik dalga boşlukta $c$ hızıyla ilerler. Havadaki hızı ise şudur:

```math
v = \frac{c}{n} \tag{9.1}
```

Burada $n$ **kırılma indisidir** (refractive index). Dalga, moleküllerin elektronlarını titreştirir. Titreşen yükler kendi dalgalarını yayar ve
bütün dalgaların toplamı ilk dalganın gerisinde kalır. Hava ne kadar yoğunsa bu geri kalma o kadar büyüktür.

Deniz seviyesinde $n$ yaklaşık 1.0003 değerindedir. Önemli olan ondalık noktadan sonraki rakamlar olduğu için **refraktivite** (refractivity) kullanılır:

```math
N = 10^6\,(n-1) \tag{9.2}
```

Refraktivite deniz seviyesinde yaklaşık 300'dür ve yükseklik arttıkça sıfıra iner.

Şimdi gecikmeyi hesaplayalım. Yolun kısa bir $ds$ parçası $ds/v = n ds/c$ kadar zaman alır. Alıcı, yolculuk süresini boşluktaki hızla
uzaklığa çevirir. Böylece şunu elde eder:

```math
c\int \frac{ds}{v} = \int n\,ds = \int ds + \int (n-1)\,ds .
```

İlk integral sinyalin gerçekten izlediği yolun uzunluğudur, ikincisi hızın daha düşük olmasından doğan gecikmedir. Sinyal en çabuk
biten yolu izler. Bu yol hafifçe eğridir, çünkü seyrek olan üst havada daha uzun yol almak kazançlıdır. Eğri yolun uzunluğu $S$, düz doğrunun
uzunluğu $\rho$ ise toplam gecikme şöyledir:

```math
T = 10^{-6}\int_{\text{yol}} N\,ds \;+\; (S-\rho) . \tag{9.3}
```

İkinci terime **bükülme** (bending) gecikmesi veya geometrik gecikme denir. 9.7 kısmında bunun 30° yükseklik açısında 1 mm, 10° yükseklik
açısında 3 cm, 5° yükseklik açısında 18 cm olduğunu hesaplayacağız. Zenitte sıfırdır.

Büyüklüğü önce kabaca hesaplayalım: Bütün atmosfer, yoğunluğu deniz seviyesindeki kadar olan bir katmana sıkıştırılsaydı bu katmanın kalınlığı
yaklaşık 8 km olurdu. $N=290$ ile bu, $290\times10^{-6}\times 8000\ \text{m} = 2.3$ m verir. Doğru sayı zaten budur.

**Troposfer dispersif değildir.** Yaklaşık 15 GHz'in altındaki frekanslarda havanın refraktivitesi frekansa bağlı değildir. Bütün GNSS
frekanslarında kod da faz da tam olarak aynı miktarda gecikir ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 6. bölüm). Bunun iki sonucu vardır. Birincisi,
iyonosferde yapılabilenin ([10. bölüm](10-ionosphere.md)) tersine, hiçbir frekans kombinasyonu bu gecikmeyi yok edemez. İkincisi, gecikme
uzaklıktaki bir değişiklik gibi görünür, bu yüzden antenin yüksekliğiyle karışabilir.

*Troposfer* sözcüğü bir alışkanlıktır. Dar anlamıyla troposfer en alt katmandır: Hava olaylarının geçtiği bu katman kutuplarda yaklaşık 8 km'ye,
ekvatorda 17 km'ye kadar uzanır. Havanın kütlesinin yaklaşık dörtte üçünü ve suyun neredeyse tamamını barındırır. Ama gecikmeye üstteki
katmanlar da katkıda bulunur. Doğru terim *nötr atmosferin gecikmesi* olurdu.

## 9.2 Havanın refraktivitesi

Hava, oranları neredeyse sabit olan kuru gazlarla miktarı sürekli değişen su buharının karışımıdır. İkisi farklı davranır.

* **Kuru moleküllerin** (azot, oksijen) kendi elektrik dipolü yoktur. Dalganın alanı elektronlarını biraz kaydırır ve böylece bir dipol
  indükler. Tek bir molekülün etkisi hep aynıdır, bu yüzden refraktivite birim hacimdeki molekül sayısıyla orantılıdır. İdeal gaz yasasına
  göre bu sayı basıncın sıcaklığa oranıyla, yani $P/T$ ile orantılıdır.
* **Su moleküllerinin** kalıcı bir dipolü vardır. İndüklenen etkiye ek olarak alan, molekülleri biraz kendi yönüne döndürür. Çarpışmalar bu
  düzeni bozar; hava ne kadar sıcaksa çarpışmalar o kadar şiddetlidir. Molekül başına etki $1/T$ ile orantılıdır, molekül sayısı da hesaba
  katılınca $1/T^2$ elde edilir.

Kuru havanın kısmi basıncı $P_d$, su buharının kısmi basıncı $e$ ve sıcaklık $T$ ile şu sonuca varılır:

```math
N = k_1\frac{P_d}{T} + k_2\frac{e}{T} + k_3\frac{e}{T^2} . \tag{9.4}
```

Formülün biçimi yukarıdaki fizikten çıkar. Sabitler ise laboratuvarda ölçülmek zorundadır. Sık kullanılan değerler [Thayer (1974)][thayer-1974] değerleridir:

| sabit | değer | neye ait |
|---|---|---|
| $k_1$ | 77.604 K/hPa | kuru hava, indüklenen dipoller |
| $k_2$ | 64.79 K/hPa | su buharı, indüklenen dipoller |
| $k_3$ | 377 600 K²/hPa | su buharı, kalıcı dipol |

Başka laboratuvarların değerleri ve ortalamalar biraz farklıdır ([Rüeger, 2002][rueger-2002] bunları tartışır ve $k_1=77.689$ K/hPa değerini yeğler). Aradaki
%0.11 fark, zenit gecikmesinde 2.5 mm eder. Bu farkla 9.12 kısmında yeniden karşılaşacağız.

Havada su damlacıkları ve buz kristalleri de bulunur. Bir gram su, damlacık halindeyken sinyali buhar halindekinden birkaç kat daha az geciktirir, çünkü
damlacığın yüzeyindeki yükler iç kısmını alana karşı perdeler. Üstelik kalın bir bulutta bile sıvı su, buhardan çok daha azdır. Bulutların yol açtığı gecikme en fazla birkaç milimetredir ve ihmal edilir.

```python
import numpy as np

K1, K2, K3 = 77.604, 64.79, 377600.0      # K/hPa, K/hPa, K^2/hPa
P, T, e = 1013.25, 288.15, 8.5            # pressure [hPa], temperature [K], vapour pressure [hPa]
dry, induced, dipole = K1 * (P - e) / T, K2 * e / T, K3 * e / T**2
print(f"dry {dry:.1f}  water, induced {induced:.1f}  water, dipole {dipole:.1f}  sum {dry + induced + dipole:.1f}")
```

```text
dry 270.6  water, induced 1.9  water, dipole 38.7  sum 311.2
```

Bu örnekte (15 °C, bağıl nem %50) buhar, moleküllerin %1'inden azdır, ama refraktivitenin %13'ünü oluşturur. Bunu yapan
kalıcı dipoldür.

## 9.3 Hidrostatik ve ıslak kısım

(9.4) formülünü yükseklik boyunca integre etmek istiyoruz. İlk terimde kuru havanın kısmi basıncı vardır ve bunu kimse ölçmez. Barometre
toplam basıncı, yani $P = P_d + e$ değerini ölçer. Aşağıdaki düzenleme toplam yoğunluğu formüle sokar; bu
düzenleme Davis ve arkadaşlarınındır ([Davis vd., 1985][davis-1985]).

İdeal gaz yasası bir kilogram gaz için şöyle yazılır:

```math
P_d = \rho_d R_d T, \qquad e = \rho_v R_v T, \qquad R_d = \frac{R}{M_d},\quad R_v=\frac{R}{M_w} \tag{9.5}
```

Burada $\rho_d$ kuru havanın, $\rho_v$ buharın yoğunluğudur; $R$ evrensel gaz sabiti, $M_d = 28.96$ g/mol ve
$M_w=18.02$ g/mol molar kütlelerdir. (Bu kısımda indisli $\rho$ mesafe değil, yoğunluktur.) Sayısal olarak $R_d = 287.05$ J/(kg K).

$P_d/T$ yerine $\rho_d R_d$ yazıyor ve toplam yoğunluğu, yani $\rho_t=\rho_d+\rho_v$ değerini kullanıyoruz:

```math
\begin{aligned}
k_1\frac{P_d}{T} &= k_1 R_d\,\rho_d = k_1 R_d\,\rho_t - k_1 R_d\,\rho_v \\
&= k_1 R_d\,\rho_t - k_1\frac{R_d}{R_v}\frac{e}{T} .
\end{aligned}
```

Son adımda $\rho_v = e/(R_vT)$ bağıntısını kullandık. $R_d/R_v$ oranı $M_w/M_d=0.622$ değerine eşittir. İkinci terim $k_2$ içeren terimle aynı
biçimdedir, bu yüzden ikisini birleştiriyoruz:

```math
N = \underbrace{k_1 R_d\,\rho_t}_{\text{hidrostatik}} + \underbrace{k_2'\frac{e}{T} + k_3\frac{e}{T^2}}_{\text{ıslak}},\qquad
k_2' = k_2 - k_1\frac{M_w}{M_d} . \tag{9.6}
```

Yukarıdaki sabitlerle $k_2' = 64.79 - 77.604\times0.622 = 16.5$ K/hPa olur.

İlk kısım *kuru* kısım değildir. Su buharı dahil bütün havanın yoğunluğunu içerir. Buna **hidrostatik** kısım denir, çünkü birazdan göreceğimiz gibi
integrali hidrostatik yasasından çıkar. (9.4)'ten (9.6)'ya geçerken ideal gaz yasası dışında hiçbir şey ihmal edilmedi, hiçbir yaklaşıklık yapılmadı.

## 9.4 Hidrostatik zenit gecikmesi basınçtan çıkar

Düşey yönde ivmelenmeyen hava dengededir: Bir katmanın alt ve üst yüzü arasındaki basınç farkı katmanın ağırlığını taşır. Kalınlığı $dh$ olan
katman için **hidrostatik denklem** şudur:

```math
dP = -\rho_t\,g\,dh . \tag{9.7}
```

Hidrostatik zenit gecikmesi (ZHD), (9.6) formülündeki ilk kısmın $h_0$ anten yüksekliğinden yukarıya doğru integralidir:

```math
\text{ZHD} = 10^{-6}k_1R_d\int_{h_0}^{\infty}\rho_t\,dh .
```

İntegral, bir metrekarenin üzerindeki havanın kütlesidir. Yüzey basıncı $P_0$ ise aynı sütunun ağırlığıdır:

```math
P_0 = \int_{h_0}^\infty \rho_t\, g\,dh = g_m\int_{h_0}^\infty\rho_t\,dh ,\qquad
g_m = \frac{\int \rho_t\,g\,dh}{\int\rho_t\,dh} , \tag{9.8}
```

Burada $g_m$, yoğunlukla ağırlıklandırılmış ortalama gravitedir. Öyleyse:

```math
\text{ZHD} = 10^{-6}\,\frac{k_1R_d}{g_m}\,P_0 . \tag{9.9}
```

Bu dikkat çekici bir sonuçtur. Sıcaklığın, sıcaklığın yükseklikle değişiminin, nemin hiçbir etkisi yoktur. Antenin yanındaki barometreyle ölçülen tek bir
sayı gecikmenin onda dokuzunu verir.

Geriye $g_m$ kalır. Gravite yükseklikle kilometrede %0.0314 azalır. Dünya döndüğü ve basık olduğu için enleme de bağlıdır:

```math
g(\varphi,h) \approx 9.8062\,\bigl(1-0.00265\cos2\varphi - 0.31\times10^{-6}\,h\bigr)\ \text{m/s}^2
```

Burada $h$ metre cinsindendir. Bu fonksiyon $h$ değişkenine göre doğrusal olduğu için ağırlıklı ortalaması, sütunun kütle merkezindeki değerine eşittir. Deniz
seviyesindeki bir istasyonda kütle merkezi yerden 7.3 km yukarıdadır. Daha yüksek bir istasyonda kütle merkezi de yukarı kayar, ama her metre için
yalnızca yaklaşık 0.9 m, çünkü yüksek bir istasyonun üzerindeki hava daha soğuk ve bu yüzden daha sıkışıktır. $h_c = 7300\ \text{m}+0.9 h$ ile ([Saastamoinen, 1972][saastamoinen-1972]) şunu elde ederiz:

```math
\begin{aligned}
g_m &= 9.8062\,\bigl(1-0.00265\cos2\varphi-0.31\times10^{-6}\,(7300+0.9\,h)\bigr)\\
&= 9.784\,\bigl(1-0.00266\cos2\varphi-0.28\times10^{-6}\,h\bigr)\ \text{m/s}^2 . \tag{9.10}
\end{aligned}
```

Şimdi sayıları (9.9) formülüne koyuyoruz. $k_1$ ve $P_0$ içindeki hPa birimleri sadeleşir ve $10^{-6}\times77.604\times287.05/9.784=0.0022768$ m/hPa elde ederiz. Sonuç,
[Saastamoinen (1972)][saastamoinen-1972] adıyla anılan formüldür; sabit burada [Davis vd. (1985)][davis-1985] çalışmasındaki biçimiyle verilmiştir:

```math
\text{ZHD} = \frac{0.0022768\,P_0}{1-0.00266\cos2\varphi-0.28\times10^{-6}\,h} \tag{9.11}
```

$P_0$ hPa, $h$ metre cinsinden girilir, sonuç metre cinsinden çıkar. Deniz seviyesinde formül 2.307 m verir. Akılda tutulacak kural şudur: **1 hPa basınç 2.3 mm gecikme eder.**
1 mm doğruluk için basıncın 0.4 hPa'ya kadar doğru olması gerekir. Basınç her 8 m yükseklik artışında 1 hPa azaldığı için barometre ile anten arasındaki yükseklik
farkı da 3 m kadar bir doğrulukla bilinmelidir.

Bütün bunları, bir atmosferi sayısal olarak integre ederek sınıyoruz.

```python
RD = 8.3143 / 28.965e-3                   # gas constant of dry air [J/(kg K)]
K2P = K2 - K1 * 18.0152 / 28.9644         # k2'

def gravity(h, lat):
    return 9.8062 * (1 - 0.00265 * np.cos(2 * lat) - 3.1e-7 * h)

def column(h0, lat, e0=8.5):
    """Atmosphere above h0: heights, temperature, pressure and vapour pressure."""
    h = h0 + np.concatenate([np.arange(0, 12000, 5.0), np.arange(12000, 100001, 20.0)])
    temp = np.maximum(288.15 - 0.0065 * h, 216.65)
    f = gravity(h, lat) / (RD * temp)     # hydrostatic equation: d(ln P) = -g / (Rd T) dh
    integral = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(h))])
    p0 = 1013.25 * (1 - 0.0065 * h0 / 288.15) ** 5.2568
    p = p0 * np.exp(-integral)
    return h, temp, p, e0 * (p / p0) ** 4

print(f"constant 1e-6 k1 Rd / 9.784 = {1e-6 * K1 * RD / 9.784:.7f} m/hPa")
for h0, lat in ((0.0, 45.0), (2000.0, 45.0), (0.0, 0.0)):
    h, temp, p, e = column(h0, np.radians(lat))
    zhd = 1e-6 * np.trapezoid(K1 * p / temp, h)
    centre = np.trapezoid(h * p / temp, h) / np.trapezoid(p / temp, h)
    formula = 0.0022768 * p[0] / (1 - 0.00266 * np.cos(2 * np.radians(lat)) - 0.28e-6 * h0)
    print(f"station {h0:4.0f} m, latitude {lat:2.0f}: centre of mass {centre:5.0f} m, integral {zhd:.4f} m, formula {formula:.4f} m")
```

```text
constant 1e-6 k1 Rd / 9.784 = 0.0022768 m/hPa
station    0 m, latitude 45: centre of mass  7342 m, integral 2.3070 m, formula 2.3070 m
station 2000 m, latitude 45: centre of mass  9087 m, integral 1.8109 m, formula 1.8109 m
station    0 m, latitude  0: centre of mass  7360 m, integral 2.3131 m, formula 2.3131 m
```

Formül üç durumda da integralle 0.1 mm'den daha iyi uyuşuyor. Gerçek havanın hidrostatik denkleme ne kadar uyduğu ayrı bir sorudur. Dağların üzerinde, fırtınalı
havada ve kuvvetli rüzgârda hava ivmelenir. Hata normalde 1 mm'nin altında kalır.

## 9.5 Standart atmosfer

Çoğu zaman barometre yoktur. Barometrenin yerini tutan en eski çözüm **standart atmosferdir**: orta enlemlerdeki ortalama koşullara karşılık gelen sabit bir profil. Deniz seviyesinde
basıncı 1013.25 hPa, sıcaklığı 15 °C alır ve sıcaklığın kilometre başına $\beta=6.5$ K düştüğünü varsayar ([U.S. Standard Atmosphere, 1976][us-standard-atmosphere-1976]).

Basıncın yüksekliğe bağlılığı hidrostatik denklemden çıkar. (9.7) denklemini $P=\rho_tR_dT$ gaz yasasına bölüyoruz:

```math
\frac{dP}{P} = -\frac{g}{R_d}\,\frac{dh}{T_0-\beta h} .
```

İki tarafın da integrali alınabilir. Sağ tarafın integrali bir logaritmadır; iç türevden $1/\beta$ çarpanı gelir:

```math
\ln\frac{P}{P_0} = \frac{g}{R_d\beta}\,\ln\frac{T_0-\beta h}{T_0}
\quad\Longrightarrow\quad
P = P_0\left(1-\frac{\beta h}{T_0}\right)^{g/(R_d\beta)} . \tag{9.12}
```

$\beta/T_0 = 0.0065/288.15=2.256\times10^{-5}$ ve $g/(R_d\beta)=9.80665/(287.05\times0.0065)=5.256$ ile bu, programların kullandığı formüle dönüşür:

```math
P = 1013.25\,\bigl(1-2.2557\times10^{-5}\,h\bigr)^{5.2568},\qquad T = 288.15-0.0065\,h . \tag{9.13}
```

Nem, bağıl nem olarak verilir ve genellikle %50 alınır. Doyma buhar basıncı yalnızca sıcaklığa bağlıdır, ama bu bağlılık çok güçlüdür: Sıcak hava çok daha fazla
su tutabilir. Alışılmış üstel biçimdeki ampirik formüllerden biri şudur:

```math
e = 6.108\,r\,\exp\frac{17.15\,T-4684}{T-38.45} \tag{9.14}
```

Burada $r$ bağıl nemdir ve 0 ile 1 arasındadır, $T$ kelvin, $e$ hPa cinsindendir. 15 °C ve %50 için $e=8.6$ hPa buluruz; örneklerde yuvarlanmış 8.5 değeri kullanılır.

Böyle bir atmosfer istasyonun yüksekliğini bilir, ama ne iklimi ne de hava durumunu bilir. Deniz seviyesindeki gerçek basınç yaklaşık 970 ile 1040 hPa arasında
değişir. Bu, zenit gecikmesinde 16 cm eder. Nemde durum daha da kötüdür. Demek ki standart atmosfer, kod ölçüleriyle bir metre doğrulukta konum için ve bir kestirimin
başlangıç noktası olarak yeterlidir.

## 9.6 Islak zenit gecikmesi

Islak zenit gecikmesi (ZWD), (9.6) formülündeki ıslak kısmın integralidir:

```math
\text{ZWD} = 10^{-6}\int_{h_0}^\infty\left(k_2'\frac{e}{T}+k_3\frac{e}{T^2}\right)dh . \tag{9.15}
```

Buhar için (9.7) gibi bir yasa yoktur, çünkü buhar dengede değildir: Su buharlaşır, yükselir, yoğunlaşır ve yeniden yere düşer. Nemli bir katman kuru havanın
üzerinde durabilir. Bu yüzden yerde yapılan bir ölçü integral hakkında pek az şey söyler. Yapabileceğimiz tek şey tipik bir profil varsaymaktır. [Askne ve Nordius (1987)][askne-nordius-1987] basıncın
bir kuvvetini kullanır:

```math
e = e_0\left(\frac{P}{P_0}\right)^{\lambda+1} . \tag{9.16}
```

$\lambda$ üssü (burada dalga boyu değildir) yaklaşık 3 değerindedir. Demek ki buhar, basıncın dördüncü kuvvetiyle azalır ve en alttaki birkaç kilometrede
toplanır. Bu profille integral çözülebilir. Hidrostatik denklem ve gaz yasasından $dh/T = -\dfrac{R_d}{g}\dfrac{dP}{P}$ gelir, dolayısıyla:

```math
\int_{h_0}^\infty\frac{e}{T}\,dh = \frac{R_d}{g_m}\int_0^{P_0}e_0\left(\frac{P}{P_0}\right)^{\lambda+1}\frac{dP}{P}
= \frac{R_d}{g_m}\,\frac{e_0}{\lambda+1} . \tag{9.17}
```

İkinci integralin paydasında $T^2$ vardır. **Su buharının ortalama sıcaklığını** şöyle tanımlıyoruz:

```math
T_m = \frac{\int (e/T)\,dh}{\int (e/T^2)\,dh} , \tag{9.18}
```

Böylece ikinci integral, birincinin $T_m$ değerine bölümü olur. Sonuç şudur:

```math
\text{ZWD} = 10^{-6}\left(k_2'+\frac{k_3}{T_m}\right)\frac{R_d}{(\lambda+1)\,g_m}\;e_0 . \tag{9.19}
```

$T_m$ yerdeki sıcaklıktan düşüktür; fark tipik olarak 10 ile 15 K arasındadır ([Bevis vd., 1992][bevis-1992]). Bu büyüklükle, ıslak gecikmenin su miktarına
çevrildiği [23. bölümde](23-atmosphere-sounding.md) yeniden karşılaşacağız.

Saastamoinen aynı türden, ama yalnızca yerdeki değerleri gerektiren bir formül verir ([Saastamoinen, 1972][saastamoinen-1972]):

```math
\text{ZWD} = 0.002277\left(\frac{1255}{T}+0.05\right)e_0 . \tag{9.20}
```

Üs 4'e yakın alınır ve $T_m$ yerdeki sıcaklık cinsinden yazılırsa (9.19) bu formüle dönüşür (alıştırma 9.4).

```python
h, temp, p, e = column(0.0, np.radians(45.0))
zwd = 1e-6 * np.trapezoid(K2P * e / temp + K3 * e / temp**2, h)
tm = np.trapezoid(e / temp, h) / np.trapezoid(e / temp**2, h)
askne = 1e-6 * (K2P + K3 / tm) * RD / (4 * 9.784) * e[0]
saast = 0.002277 * (1255 / temp[0] + 0.05) * e[0]
print(f"Tm = {tm:.1f} K; ZWD: integral {zwd:.4f} m, Askne and Nordius {askne:.4f} m, Saastamoinen {saast:.4f} m")
```

```text
Tm = 274.5 K; ZWD: integral 0.0867 m, Askne and Nordius 0.0868 m, Saastamoinen 0.0853 m
```

Örnekteki profil (9.16) biçiminde olduğu için formül integralle uyuşmak zorundadır. Gerçekte iki formülün hatası da birkaç santimetredir, çünkü (9.16)
yalnızca bir ortalamadır.

ZWD'nin büyüklük mertebesi şöyledir: kutup ve çöl havasında yaklaşık 1 ila 5 cm, Avrupa'da 10 ila 20 cm, nemli tropiklerde 30 ila 40 cm ([Bevis vd., 1992][bevis-1992]). Bir hava
cephesi geçerken birkaç saat içinde birkaç santimetre değişebilir. Hidrostatik gecikme on kat daha büyüktür, ama basınçtan birkaç milimetreye kadar bilinir ve yavaş
değişir. Islak gecikme küçüktür, ama asıl sorun odur.

ZWD istasyonun yüksekliğiyle nasıl değişir? (9.16) formülünden ve basıncın azalmasından, ölçek yüksekliği 2 ile 2.5 km arasında olan bir üstel fonksiyon
çıkar. Yaygın kural şudur ([Kouba, 2008][kouba-2008]):

```math
\text{ZWD}(h) = \text{ZWD}(H)\,e^{-(h-H)/2000\,\text m} . \tag{9.21}
```

![Yüksekliğe bağlı olarak hidrostatik ve ıslak refraktivite](figures/ch09-refractivity.svg)

*Örnek atmosferin refraktivitesi. Hidrostatik kısım (solda) stratosferin içlerine kadar uzanır; gecikmenin yarısı 5.5 km'nin altında oluşur. Islak kısım
(sağda, farklı ölçekte) birkaç kilometre sonra biter; yarısı 1.5 km'nin altında oluşur.*

## 9.7 Zenitten uyduya: mapping fonksiyonu

### Düz Dünya

Atmosferin, düz bir Dünya'nın üzerindeki yatay katmanlardan oluştuğunu varsayalım. Yükseklik açısı $E$ olan bir ışın, kalınlığı $dh$ olan bir katmanı
geçmek için her katmanda $ds=dh/\sin E$ kadar yol alır. Bu yüzden eğik doğrultudaki gecikme (slant delay), zenit gecikmesinin şu fonksiyonla çarpımıdır:

```math
m(E) = \frac{1}{\sin E} . \tag{9.22}
```

Eğik gecikmenin zenit gecikmesine oranına **mapping fonksiyonu** denir. (9.22) formülünün hatası 30° yükseklik açısında %0.4'tür, bu da 17 mm eder. Formül 5°
için 11.47 verir, oysa doğrusu 10.13'tür; hata 3 m'dir. Ufukta ise sonsuza gider.

![Eğri katmanlardan geçen ışın üst katmanlara daha dik bir açıyla girer](figures/ch09-slant-path.svg)

*Düz Dünya neden işe yaramaz. Katmanlar eğridir. Işın yukarı çıkarken her katmana bir öncekinden daha dik bir açıyla girer, bu yüzden üst katmanlarda daha az
yol alır. (Atmosferin kalınlığı abartılı çizilmiştir.)*

### Eğri katmanlar

Yarıçapı $R$ olan bir kürede, Dünya'nın merkezi, alıcı ve ışının $h$ yüksekliğindeki noktası bir üçgen oluşturur. Bu üçgen, o noktadaki yükseklik açısını, yani $E_h$ açısını
verir: Düz ışının merkeze en kısa uzaklığı $R\cos E$, aynı zamanda da $(R+h)\cos E_h$ olduğundan şu bağıntı çıkar:

```math
\cos E_h = \frac{R}{R+h}\cos E . \tag{9.23}
```

Bir katmandaki yol $ds = dh/\sin E_h$ kadardır. $R$ yanında küçük kalan yükseklikler için $(R/(R+h))^2\approx1-2h/R$ yazılabilir, böylece:

```math
\frac{ds}{dh} = \frac1{\sqrt{1-\cos^2E_h}}
\approx \frac{1}{\sqrt{\sin^2E+\frac{2h}{R}\cos^2E}} . \tag{9.24}
```

Bunu (9.22) ile karşılaştırın: Eğrilik, kökün içine $2h/R$ terimini ekler. $h=8$ km için bu terim 0.0025'tir, yani $E=2.9°$ açısındaki $\sin^2E$ kadar büyüktür. Büyük yükseklik açılarında önemi yoktur; ufka
yakın yerlerde ise gecikmenin sonlu kalmasını sağlayan odur.

### Sürekli kesir

Bir adım daha atıp, refraktivitesi $H$ ölçek yüksekliğiyle üstel olarak, yani $N=N_0e^{-h/H}$ biçiminde azalan bir atmosferin mapping fonksiyonunu hesaplayabiliriz.
$s=\sin E$ yazıyor, $\cos^2E\approx1$ alıyor (eğriliğin önemli olduğu yerde bu doğrudur) ve $x=h/H$ ile $q=2H/R$ kısaltmalarını kullanıyoruz:

```math
m(E) = \frac{\int e^{-h/H}\,\frac{ds}{dh}\,dh}{\int e^{-h/H}dh} = \int_0^\infty\frac{e^{-x}\,dx}{\sqrt{s^2+q\,x}} . \tag{9.25}
```

$u^2=(s^2+qx)/q$ dönüşümü bunu iyi bilinen bir integrale, tümleyici hata fonksiyonu $\mathrm{erfc}$ ile yazılan integrale çevirir:

```math
m(E) = \frac{2}{\sqrt q}\,e^{t^2}\int_t^\infty e^{-u^2}du = \sqrt{\frac{\pi}{q}}\,e^{t^2}\mathrm{erfc}(t),\qquad t=\frac{s}{\sqrt q} .
```

Bu fonksiyonun **sürekli kesir** (continued fraction) biçiminde klasik bir açılımı vardır (türetilişi alıştırma 9.7'de):

```math
\sqrt\pi\,e^{t^2}\mathrm{erfc}(t) = \cfrac{1}{t+\cfrac{1/2}{t+\cfrac{1}{t+\cfrac{3/2}{t+\cdots}}}}
```

$\sqrt q$ ile bölüyor ve çarpanları kesirlerin içine taşıyoruz. Aşağıya doğru her basamakta pay $q$ ile çarpılır:

```math
m(E) = \cfrac{1}{\sin E+\cfrac{a}{\sin E+\cfrac{b}{\sin E+\cfrac{c}{\sin E+\cdots}}}},\qquad
a=\frac{H}{R},\quad b=\frac{2H}{R},\quad c=\frac{3H}{R} . \tag{9.26}
```

[Marini (1972)][marini-1972] bu biçimi yalnızca yüksekliğe bağlı olan herhangi bir profil için kullandı; o zaman $a$, $b$, $c$ artık tek bir ölçek yüksekliğine bağlı değildir. Uygulamada yalnızca üç
katsayı tutulur. Son olarak, mapping fonksiyonu tanımı gereği zenitte 1 olmalıdır. Bunun için $\sin E=1$ değerindeki sonuca bölünür ([Niell, 1996][niell-1996]):

```math
m(E) = \frac{1+\cfrac{a}{1+\cfrac{b}{1+c}}}{\sin E+\cfrac{a}{\sin E+\cfrac{b}{\sin E+c}}} . \tag{9.27}
```

Bugün kullanılan bütün mapping fonksiyonları bu biçimdedir. Türetme bize katsayıların anlamını da söyler. İlk katsayı $a=H/R$, atmosferin kalınlığının
Dünya'nın yarıçapına oranıdır. Hidrostatik kısımda $H\approx8$ km ile bu oran $1.26\times10^{-3}$ olur; gerçek modellerde uydurmayla bulunan değerler 1.2 ile $1.3\times10^{-3}$ arasındadır. Islak kısımda
$H\approx2$ km olduğu için daha küçük bir değer çıkmalıdır; modellerde bu değer 0.5 ile $0.6\times10^{-3}$ arasındadır. **Islak mapping fonksiyonunun hidrostatik
olandan büyük olması** bundandır: Buhar yere yakındır ve ışın orada henüz yatıktır.

```python
from math import erfc, exp, pi, sqrt

EARTH = 6371e3

def fraction(s, a, b, c):
    return (1 + a / (1 + b / (1 + c))) / (s + a / (s + b / (s + c)))

H = 8000.0
q = 2 * H / EARTH
print("elevation  1/sin E   erfc   fraction (3 terms)   fraction (30 terms)")
for el in (30, 10, 5, 3):
    s = np.sin(np.radians(el))
    t = s / sqrt(q)
    value = s
    for k in range(30, 0, -1):
        value = s + k * q / 2 / value
    three = 1 / (s + (q / 2) / (s + q / (s + 1.5 * q)))
    print(f"{el:6d} {1 / s:10.3f} {sqrt(pi / q) * exp(t * t) * erfc(t):8.3f} {three:10.3f} {1 / value:20.3f}")
```

```text
elevation  1/sin E   erfc   fraction (3 terms)   fraction (30 terms)
    30      2.000    1.990      1.990                1.990
    10      5.759    5.544      5.545                5.544
     5     11.474   10.130     10.194               10.130
     3     19.107   14.705     15.321               14.705
```

30 terimle kesir hata fonksiyonuna eşittir. Üç terimle 5° yükseklik açısında %0.6, 3° yükseklik açısında %4 fazla çıkar. Bu yüzden programlar kuramsal $c=3H/R$ değerini değil,
0.06'ya yakın, daha büyük bir etkin değer kullanır; bu değer, atılan bütün terimlerin görevini üstlenir.

### Işın izleme

Gerçek yol büküktür. Snell'in kırılma yasası, kırılma indisi $n$ olan küresel katmanlarda şu biçimi alır:

```math
n\,r\cos E_h = \text{ışın boyunca sabit},\qquad r=R+h . \tag{9.28}
```

$n=1$ için bu yine (9.23) denklemidir. $N$ profili biliniyorsa bir ışın alıcıdan yukarıya doğru izlenebilir ve gecikmeler toplanabilir. Buna **ışın izleme** (ray tracing) denir. Bundan iki büyüklük elde edilir: katmanlardaki
gecikme ve (9.3) formülündeki $S-\rho$ bükülme terimi.

Burada ince bir nokta vardır. Işın antene, uyduya giden düz doğrudan biraz daha dik gelir. Bize mapping fonksiyonu düz doğrunun yönüne bağlı olarak gerekir, çünkü
koordinatlardan hesaplayabildiğimiz yön budur. Örnek, bu *vakum yükseklik açısını* (vacuum elevation) döndürür.

```python
h, temp, p, e = column(0.0, np.radians(45.0))
n_hyd, n_wet = K1 * p / temp, K2P * e / temp + K3 * e / temp**2
zhd, zwd = 1e-6 * np.trapezoid(n_hyd, h), 1e-6 * np.trapezoid(n_wet, h)
ORBIT = 26560e3                                                    # radius of a GPS orbit [m]

def trace(arrival):
    """Ray that arrives with this elevation [rad]: hydrostatic and wet delay, bending, vacuum elevation."""
    r = EARTH + h
    n = 1 + 1e-6 * (n_hyd + n_wet)
    cos_e = n[0] * r[0] * np.cos(arrival) / (n * r)                # Snell on the sphere
    sin_e = np.sqrt(1 - cos_e**2)
    hyd, wet = (1e-6 * np.trapezoid(x / sin_e, h) for x in (n_hyd, n_wet))
    cos_s = cos_e[-1] * r[-1] / ORBIT                              # above the air: straight on to the satellite
    length = np.trapezoid(1 / sin_e, h) + ORBIT * np.sqrt(1 - cos_s**2) - r[-1] * sin_e[-1]
    angle = np.trapezoid(cos_e / sin_e / r, h) + np.arccos(cos_s) - np.arccos(cos_e[-1])     # at the centre of the Earth
    dx, dy = ORBIT * np.sin(angle), ORBIT * np.cos(angle) - r[0]   # satellite, seen from the receiver
    return hyd, wet, length - np.hypot(dx, dy), np.arctan2(dy, dx)

print("vacuum elevation   m hydrostatic   m wet   1/sin E   bending [m]")
for arrival in (30.0, 15.0, 10.0, 7.0, 5.0, 3.0):
    hyd, wet, bend, el = trace(np.radians(arrival))
    print(f"{np.degrees(el):12.3f} {(hyd + bend) / zhd:16.4f} {wet / zwd:12.4f} {1 / np.sin(el):8.3f} {bend:11.3f}")
```

```text
vacuum elevation   m hydrostatic   m wet   1/sin E   bending [m]
      29.969           1.9946       1.9984    2.002       0.001
      14.934           3.8165       3.8497    3.880       0.010
       9.902           5.6034       5.7111    5.815       0.032
       6.863           7.7819       8.0689    8.368       0.085
       4.817          10.4364      11.1136   11.908       0.199
       2.730          15.5313      17.6447   20.993       0.610
```

Örnekte de yapıldığı gibi, bükülme anlaşma gereği hidrostatik kısma sayılır ([Boehm vd., 2006][boehm-2006]). 5° ile gelen bir ışın düz doğrudan 0.18° daha diktir. Düz doğru havanın üst kenarına değil, uyduya kadar gitmelidir: Bükülmenin neredeyse tamamı
en alttaki birkaç kilometrede olur; doğru 100 km yükseklikte bitirilseydi açı ve bükülme %10 ile %20 arasında küçük çıkardı.

![Küçük yükseklik açılarında eğik gecikme çarpanları](figures/ch09-mapping.svg)

*Solda: küçük yükseklik açılarında mapping fonksiyonları. Sağda: eğik gecikme eksi $\text{ZHD}/\sin E$, yani 2.3 m zenit gecikmesi için düz Dünya varsayımının hatası.*

## 9.8 Uygulamada kullanılan mapping fonksiyonları

Her ölçü için ışın izlemek zahmetli olurdu. Bunun yerine birkaç ışın izlenir, (9.27) bunlara bir kez uydurulur ve yalnızca $a$, $b$, $c$ dağıtılır. Modeller,
bu katsayıların neye bağlı olduğu bakımından birbirinden ayrılır.

**NMF.** [Niell (1996)][niell-1996] katsayıları standart profillere uydurdu. Hidrostatik katsayılar beş enlem için, bir ortalama değer ve bir yıllık salınımla tablo halinde verilir. $a$ için formül şöyledir ($b$ ve $c$ için de
aynısı geçerlidir):

```math
a(\varphi,t) = a_{\text{avg}}(\varphi) - a_{\text{amp}}(\varphi)\cos\frac{2\pi\,(\text{doy}-28)}{365.25} . \tag{9.29}
```

Burada doy yılın günüdür. Kuzey enlemlerinde atmosfer 28 Ocak dolayında en soğuk ve en sıkışık halindedir, bu yüzden $a$ o sırada en küçüktür; güney yarımkürede yarım yıl eklenir. Islak katsayılar yalnızca
enleme bağlıdır. Hava durumu verisi gerekmez.

**Yükseklik düzeltmesi.** Deniz seviyesi katsayılarıyla (9.27) kesri, dağdaki bir istasyon için doğru değildir. İstasyonun üzerindeki hava katmanı daha incedir ve bağıntı düz Dünya'daki bağıntıya yaklaşır. Niell
hidrostatik kısma şunu ekler:

```math
\Delta m(E) = \left(\frac1{\sin E}-m_{\text{ht}}(E)\right)\frac{h}{1000\ \text m} \tag{9.30}
```

Burada $m_{\text{ht}}$, $a=2.53\times10^{-5}$, $b=5.49\times10^{-3}$, $c=1.14\times10^{-3}$ ile hesaplanan (9.27) fonksiyonudur. Düzeltme 5° yükseklik açısında kilometre başına 0.022'dir, yani 5 cm gecikme eder. Islak kısım düzeltilmez.

**VMF1**, yani Vienna Mapping Function 1 ([Boehm vd., 2006][boehm-2006]), $a$ katsayısını o günkü hava durumundan alır. Düşünce basittir. Üç katsayıdan etkisi açık ara en büyük olan $a$ katsayısıdır. Öyleyse $b$ ve $c$ iyi ortalama değerlere sabitlenir, sayısal hava tahmin
modelinde küçük bir yükseklik açısında (3.3°) *tek* bir ışın izlenir ve (9.27), fonksiyonun tam bu gecikmeyi vermesini sağlayan $a$ için çözülür. Bu doğrusal bir denklemdir. $s=\sin E$,
$\beta_s=s+b/(s+c)$ ve $\beta_1=1+b/(1+c)$ kısaltmalarıyla $m (s+a/\beta_s)=1+a/\beta_1$ denkleminden şu sonuç çıkar:

```math
a = \frac{1-m\,s}{m/\beta_s-1/\beta_1} . \tag{9.31}
```

Bu işlem altı saatte bir yapılır. VMF1'de $b_h=0.0029$, $b_w=0.00146$ ve $c_w=0.04391$ sabittir, $c_h$ ise enleme ve mevsime bağlıdır.

```python
hyd, wet, bend, el3 = trace(np.radians(3.3))
s, m3, b, c = np.sin(el3), (hyd + bend) / zhd, 0.0029, 0.062
a = (1 - m3 * s) / (m3 / (s + b / (s + c)) - 1 / (1 + b / (1 + c)))
print(f"a from one ray at {np.degrees(el3):.2f} deg: {a:.6f}")
for arrival in (4.0, 5.0, 7.0, 10.0, 20.0):
    hyd, wet, bend, el = trace(np.radians(arrival))
    error = fraction(np.sin(el), a, b, c) * zhd - (hyd + bend)
    print(f"elevation {np.degrees(el):6.2f}: error of the hydrostatic slant delay {1000 * error:5.1f} mm")
```

```text
a from one ray at 3.05 deg: 0.001245
elevation   3.78: error of the hydrostatic slant delay  -8.2 mm
elevation   4.82: error of the hydrostatic slant delay  -7.5 mm
elevation   6.86: error of the hydrostatic slant delay  -4.4 mm
elevation   9.90: error of the hydrostatic slant delay  -2.4 mm
elevation  19.95: error of the hydrostatic slant delay  -0.5 mm
```

Kesrin üç katsayısı olmasına karşın, eğik gecikmenin hatasını bütün yükseklik açılarında 1 cm'nin altında tutmak için tek bir ışın yeter. Bulunan $a$ değeri de gerçekçidir: Niell'in tablosu 45° enlem için 0.00125 verir.

**VMF3** ([Landskron ve Böhm, 2018a][landskron-bohm-2018a]) onun ardılıdır. $a$ katsayıları yine altı saatte bir, bu kez 3° yükseklik açısındaki ışınlardan elde edilir. $b$ ve $c$ artık sabit değildir, yere ve mevsime bağlıdır: 12. dereceye kadar bir
küresel harmonik açılımıyla verilirler (küresel harmonikler, sinüs ve kosinüsün bir doğru üzerinde yaptığını küre üzerinde yapan, küredeki desenleri betimleyen fonksiyonlardır; ayrıntısı [10. bölümdedir](10-ionosphere.md)). Her harmoniğin bir ortalama değeri, bir yıllık ve bir altı aylık terimi vardır. Bunlar
çok sayıda yükseklik açısında ışın izlemeyle bulunan gecikmelere bir kez uydurulmuştur ve hiç değişmez.

**GPT2w** ([Böhm vd., 2015][bohm-2015]) ve **GPT3** ([Landskron ve Böhm, 2018a][landskron-bohm-2018a]), hava durumu verisine erişimi olmayan kullanıcılar için hazırlanmış *ampirik* akrabalardır. Basınç, sıcaklık, nem, sıcaklığın yükseklikle azalma oranı (lapse rate), $T_m$,
$\lambda$ ve $a$ katsayıları için ortalama değerleri, yıllık ve altı aylık genlikleri bütün Dünya'yı kaplayan bir gridde verirler. Bir grid noktasındaki herhangi bir $X$ büyüklüğü şöyle hesaplanır:

```math
X(t) = X_0 + A_1\cos\Omega t+B_1\sin\Omega t+A_2\cos2\Omega t+B_2\sin2\Omega t,\qquad \Omega=\frac{2\pi}{365.25\ \text{d}} . \tag{9.32}
```

Bunlardan (9.11) ile ZHD, (9.19) ile ZWD bulunur; mapping fonksiyonları için $b$ ve $c$ VMF1'den (GPT2w) veya VMF3'ten (GPT3) alınır. Böyle bir model bir yerin iklimini bilir, ama bugünkü havayı bilmez.

| model | zenit gecikmelerinin kaynağı | $a$ katsayısının kaynağı | $b$, $c$ | hava durumunu bilir mi |
|---|---|---|---|---|
| standart atmosfer ve Niell | (9.11), (9.13) formülleri | tablo: enlem, mevsim | tablo | hayır |
| GPT2w ve VMF1 | grid, iklim | grid, iklim | sabit, $c_h$ mevsimlik | hayır |
| GPT3 ve VMF3 | grid, iklim | grid, iklim | küresel harmonikler, mevsimlik | hayır |
| VMF3 | hava tahmin modeli, 6 h | hava tahmin modeli, 6 h | küresel harmonikler, mevsimlik | evet |

## 9.9 Gridden istasyona

VMF3 gibi ürünler 1°'ye 1°'lik bir gridin noktalarında 0, 6, 12 ve 18 h için verilir ([Landskron ve Böhm, 2018a][landskron-bohm-2018a]). İstasyonumuz ise noktaların arasında, başka bir yükseklikte ve başka bir zamandadır. Adımların sırası önemlidir.

1. **Zaman.** İstasyonun çevresindeki dört noktanın her birinde, ölçü anını çevreleyen iki epok arasında doğrusal enterpolasyon yapılır.
2. **Yükseklik.** Her noktanın zenit gecikmeleri, grid noktasının $H$ yüksekliğinden istasyonun $h$ yüksekliğine indirgenir. Bu, yatay enterpolasyondan *önce* yapılmalıdır, çünkü
   komşu noktalar arasındaki yükseklik farkı 1000 m'yi aşabilir ve 1000 m, hidrostatik gecikmede 25 cm eder. Hidrostatik gecikmede yol basınçtan geçer ([Kouba, 2008][kouba-2008]): (9.11) tersine çevrilerek $H$ yüksekliğindeki basınç bulunur, bu basınç (9.12) yasasıyla taşınır:

   ```math
   p(h) = p(H)\,\bigl(1-2.26\times10^{-5}\,(h-H)\bigr)^{5.225} , \tag{9.33}
   ```

   Ardından (9.11), $h$ yüksekliğinde uygulanır. Islak gecikme (9.21) kuralına uyar.
3. **Mapping.** Her noktada mapping fonksiyonları o noktanın $a$, $b$, $c$ katsayılarıyla hesaplanır. Gridlerdeki hidrostatik $a$ değerleri sıfır yüksekliğine aittir, bu yüzden (9.30) istasyonun yüksekliğiyle uygulanır.
4. **Yatay konum.** **Bilineer** enterpolasyon yapılır. $w_\varphi$ istasyonun güneydeki (0) ve kuzeydeki (1) noktalar arasındaki yeri, $w_\lambda$ ise batıdaki (0) ve doğudaki (1) noktalar arasındaki yeri olsun. O zaman:

   ```math
   X = (1-w_\varphi)(1-w_\lambda)X_{SW}+(1-w_\varphi)w_\lambda X_{SE}+w_\varphi(1-w_\lambda)X_{NW}+w_\varphi w_\lambda X_{NE} . \tag{9.34}
   ```

   Bu, iki paralel boyunca birer doğrusal enterpolasyon, ardından iki sonuç arasında bir doğrusal enterpolasyon demektir. Dört ağırlığın toplamı 1'dir.

Bunu, Bern yakınında 956 m yükseklikteki bir nokta için gerçek dosyalarla elle yapıyor ve yazılımla karşılaştırıyoruz.

```python
from pygnsslab.models.vmf3 import VMF3Grid, read_orography, read_vmf3_grid, vmf3_bc

files = ["tests/data/V3GR_20240409.H00_sample.gz", "tests/data/V3GR_20240409.H06_sample.gz"]
before, after = (read_vmf3_grid(f) for f in files)
heights = read_orography("tests/data/orography_ell_1x1_sample.txt.gz")
lat, lon, height = 46.8771, 7.4653, 956.4
epoch, w_time = np.datetime64("2024-04-09T01:30"), 1.5 / 6

def slant(el):
    sums = np.zeros(4)
    for la, lo in ((46.5, 6.5), (46.5, 7.5), (47.5, 6.5), (47.5, 7.5)):
        i, j = np.flatnonzero(before.lat == la)[0], np.flatnonzero(before.lon == lo)[0]
        ah, aw, zhd, zwd = ((1 - w_time) * before.values[k][i, j] + w_time * after.values[k][i, j] for k in ("ah", "aw", "zhd", "zwd"))
        top = float(heights.at(la, lo))
        g = lambda h: 1 - 0.00266 * np.cos(2 * np.radians(lat)) - 0.28e-6 * h
        p = zhd * g(top) / 0.0022768 * (1 - 2.26e-5 * (height - top)) ** 5.225
        zwd *= np.exp(-(height - top) / 2000)
        bh, bw, ch, cw = vmf3_bc(np.radians(la), np.radians(lo), epoch)
        s = np.sin(el)
        mh = fraction(s, ah, bh, ch) + (1 / s - fraction(s, 2.53e-5, 5.49e-3, 1.14e-3)) * height / 1000
        w = (1 - abs(lat - la)) * (1 - abs(lon - lo))              # the points are 1 degree apart
        if el > 1.5:
            print(f"point {la} {lo}: height {top:6.1f} m, ZHD there {zhd:.4f}, at the station {0.0022768 * p / g(height):.4f} m, weight {w:.3f}")
        sums += w * np.array([0.0022768 * p / g(height), zwd, mh, fraction(s, aw, bw, cw)])
    return sums

model = VMF3Grid.read(files, heights)
for el in (90.0, 5.0):
    print(f"{el:4.0f} deg by hand  ", np.round(slant(np.radians(el)), 5))
    d = model.delay(epoch, np.radians(lat), np.radians(lon), height, np.radians(el))
    print(f"{el:4.0f} deg pygnsslab", np.round([d.zhd, d.zwd, float(d.mh), float(d.mw)], 5))
```

```text
point 46.5 6.5: height  924.1 m, ZHD there 2.0785, at the station 2.0706 m, weight 0.022
point 46.5 7.5: height 1451.9 m, ZHD there 1.9538, at the station 2.0705 m, weight 0.601
point 47.5 6.5: height  572.8 m, ZHD there 2.1635, at the station 2.0676 m, weight 0.013
point 47.5 7.5: height  586.9 m, ZHD there 2.1585, at the station 2.0662 m, weight 0.364
  90 deg by hand   [2.06891 0.10667 1.      1.     ]
  90 deg pygnsslab [2.06891 0.10667 1.      1.     ]
   5 deg by hand   [ 2.06891  0.10667 10.14636 10.77103]
   5 deg pygnsslab [ 2.06891  0.10667 10.14636 10.77103]
```

Noktalar farklı yüksekliklerde olduğu için grid noktalarındaki gecikmeler 21 cm'ye varan farklar gösterir. İstasyonun yüksekliğine indirgendikten sonra 4 mm içinde uyuşurlar. Artık enterpolasyonun bir zararı yoktur.

## 9.10 Yatay gradyanlar

Şimdiye kadar gecikme yalnızca yükseklik açısına bağlıydı. Gerçekte atmosfer ekvator yönünde, kutup yönünde olduğundan daha kalındır; bir hava cephesi de gökyüzünün bir yanını öbüründen daha nemli yapar ([Landskron ve Böhm, 2018b][landskron-bohm-2018b]).

Refraktivitenin yatay bir yönde doğrusal değiştiğini varsayalım. $h$ yüksekliğinde ve istasyondan $\mathbf x$ yatay uzaklığında değeri şudur:

```math
N(\mathbf x,h) = N(0,h) + \nabla N(h)\cdot\mathbf x .
```

Azimutu $\alpha$, yükseklik açısı $E$ olan uydu $\mathbf x = h\cot E (\cos\alpha,\sin\alpha)$ ışını boyunca görülür (kuzey, doğu). Düz bir Dünya üzerinde, $ds=dh/\sin E$ ile, ek gecikme şöyledir:

```math
\Delta T = \frac{\cot E}{\sin E}\left(G_n\cos\alpha+G_e\sin\alpha\right),\qquad
\begin{pmatrix}G_n\\G_e\end{pmatrix} = 10^{-6}\int_0^\infty h\,\nabla N(h)\,dh . \tag{9.35}
```

$G_n$ ve $G_e$ gecikmenin **gradyanlarıdır**. Birimleri uzunluk birimidir; tipik olarak milimetrenin onda birkaçı ile 1 mm arasında, olağanüstü hava koşullarında birkaç milimetredir. Öndeki çarpan $1/(\sin E\tan E)$ değerine eşittir. Bu çarpan mapping fonksiyonundan çok daha hızlı büyür: 1 mm'lik
bir gradyan 30° yükseklik açısında 3.5 mm, 7° yükseklik açısında ise 5.5 cm gecikmeye yol açar (burada etkisi hissedilmeye başlayan, (9.36)'daki $C$ sabitiyle birlikte).

Ufka yakın yerlerde eğrilik yine önem kazanır. İntegrasyonu (9.24) ile yineliyoruz. Işının $h$ yüksekliğindeki yatay uzaklığı, $\cos E\approx1$ için, $w=\sqrt{s^2+2h/R}$ olmak üzere $x=R (w-s)$ kadardır ve $ds=dh/w$ olur. Bir $g(h)$ gradyan profili için:

```math
\Delta T = 10^{-6}\int g\,\frac{x}{w}\,dh = 10^{-6}\int g\,R\left(1-\frac{s}{w}\right)dh ,\qquad
1-\frac{s}{w} = \frac{h}{Rs^2}-\frac32\frac{h^2}{R^2s^4}+\dots
```

Bunu $G/(s^2+C) = \dfrac{G}{s^2}\left(1-\dfrac{C}{s^2}+\dots\right)$ ile karşılaştırınca şunu buluruz:

```math
m_g(E) = \frac{1}{\sin E\tan E+C},\qquad C = \frac{3}{2R}\,\frac{\int g\,h^2dh}{\int g\,h\,dh} . \tag{9.36}
```

Bu, [Chen ve Herring (1997)][chen-herring-1997] çalışmasının **gradyan mapping fonksiyonudur**. Ölçek yüksekliği $H_g$ olan üstel bir profil için $C=3H_g/R$ elde ederiz. Alışılmış değerler hidrostatik gradyanlar için $C=0.0031$ ($H_g=6.6$ km), ıslak gradyanlar için $C=0.0007$ ($H_g=1.5$ km), tek bir tür kullanılıyorsa $C=0.0032$ değeridir.

Konuya başka bir açıdan da bakılabilir: Bütün atmosferi uyduya doğru küçük bir $\delta$ açısı kadar eğelim. O zaman ışının katmanlara göre yükseklik açısı $E-\delta$ olur. $m=1/\sin E$ ile gecikme $-\delta m'(E) \text{ZTD}=\delta \text{ZTD}\cos E/\sin^2E$ kadar değişir; bu da
yine $\cot E/\sin E$ çarpanıdır. Demek ki gradyan, zenit gecikmesi ile eğim açısının çarpımıdır: $G=\delta \text{ZTD}$. 1 mm'lik bir gradyan 0.025° eğime karşılık gelir.

![Eğilmiş bir atmosfer](figures/ch09-gradient.svg)

*Yatay gradyan, katmanların eğilmesi gibi etki eder. Soldan gelen sinyalin hava içindeki yolu daha uzundur.*

İhmal edilen bir gradyan yatay konumu bozar. Saat ve yükseklik onu soğuramaz, çünkü işareti gökyüzünün karşılıklı yanlarında terstir.

## 9.11 Islak gecikmenin kestirilmesi

Önceki kısımlardaki modeller zenitte 1 ile 4 cm arasında bir hata bırakır; bunun neredeyse tamamı ıslak kısımdan gelir. Santimetre doğruluğunda konum için bu çok fazladır. Çözüm, ıslak zenit gecikmesini, yani $Z_w$ büyüklüğünü bilinmeyen saymaktır. Gözlem denkleminde bir uydunun gecikmesi şu hale gelir:

```math
T = m_h(E)\,\text{ZHD} + m_w(E)\,Z_w + m_g(E)\,(G_n\cos\alpha+G_e\sin\alpha) \tag{9.37}
```

ZHD bir modelden alınır; $Z_w$, çoğu zaman da $G_n$ ve $G_e$ parametredir. Tasarım matrisine $\partial T/\partial Z_w=m_w(E)$ sütunu eklenir. Kestirilen $Z_w$, yanlış mapping fonksiyonuyla da olsa, hidrostatik gecikmenin hatasını da soğurur. Bu yüzden ZTD $=$ ZHD $+Z_w$ toplamı güvenilirdir, oysa iki kısım ayrı ayrı ancak
ZHD modeli kadar iyidir.

**Zamanla değişir.** Hava yerinde durmaz. Filtrede $Z_w$ random walk olarak süreç gürültüsü alır ([Kouba, 2015][kouba-2015], 4. kısım; [5. bölüm](05-kalman-filter.md)):

```math
Z_w(t+\Delta t) = Z_w(t)+\eta,\qquad \sigma_\eta^2 = q^2\,\Delta t . \tag{9.38}
```

$q=10^{-4}\ \text{m}/\sqrt{\text s}$ ile gecikme bir saatte $10^{-4}\sqrt{3600}=6$ mm (bir standart sapma), bir günde 3 cm değişebilir. $q$ çok küçükse filtre bir hava cephesini izleyemez ve hata yüksekliğe geçer. Çok büyükse parametre zaman boyunca ortalama almanın yararını yitirir ve gürültüyü izler.

**Yükseklikten ayrılabilir mi?** Tasarım matrisinin sütunlarına yükseklik açısının fonksiyonu olarak bakalım:

| parametre | sütun | 90°'den 10°'ye inerken |
|---|---|---|
| yükseklik $h$ | $-\sin E$ | $-1$ değerinden $-0.17$ değerine |
| alıcı saati $c dt_r$ | $1$ | sabit |
| ıslak zenit gecikmesi $Z_w$ | $m_w(E)\approx1/\sin E$ | 1'den 5.7'ye |

Büyük yükseklik açılarında bu üç fonksiyon neredeyse doğrusal bağımlıdır. Zenit yakınında, $\sin E=1-\epsilon$ ile, $1/\sin E\approx1+\epsilon = 2-\sin E$ olur: Gecikme sütunu, saat sütununun iki katı ile yükseklik sütununun bir kombinasyonudur. $1/\sin E$ ancak küçük yükseklik açılarında bir doğrudan ayrılıp bükülür. Islak gecikmeyi yükseklikten ayırmak için alçak uydular *gereklidir*; oysa gürültünün,
multipath'in ve mapping fonksiyonu hatalarının en büyük olduğu yer tam da orasıdır. Yükseklik açısı sınırının (elevation mask) seçimi bir uzlaşmadır.

![Birbirinden ayrılması gereken üç sütun](figures/ch09-columns.svg)

*Tasarım matrisinin sütunları, yatay eksende $\sin E$. Yükseklik ve saat birer doğrudur. Gecikme bir eğridir ve onu öteki ikisinden ayıran yalnızca eğriliğidir. Kesikli çizgi, 30° üzerinde saat ile yüksekliğin en iyi kombinasyonudur.*

Bunu, yükseklik açısı sınırının üzerine düzgün dağılmış uydularla dolu bir gökyüzü ve $\sin^2E$ ile orantılı ağırlıklar için sayıya döküyoruz.

```python
def height_effects(mask, n=400):
    s0 = np.sin(np.radians(mask))
    s = s0 + (1 - s0) * (np.arange(n) + 0.5) / n                   # uniform on the sphere
    az = np.radians(137.50776) * np.arange(n)
    ce = np.sqrt(1 - s**2)
    mw = fraction(s, 5.8e-4, 1.46e-3, 4.39e-2)
    mh = fraction(s, 1.25e-3, 2.9e-3, 6.2e-2)
    A = np.column_stack([-ce * np.sin(az), -ce * np.cos(az), -s, np.ones(n), mw])
    W = s**2
    solve = lambda A, y: np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * y))
    Q = np.linalg.inv(A.T @ (W[:, None] * A))
    Q4 = np.linalg.inv(A[:, :4].T @ (W[:, None] * A[:, :4]))
    wrong = 2.3 * (fraction(s, 1.01 * 1.25e-3, 2.9e-3, 6.2e-2) - mh)       # coefficient a 1 % too large
    return (Q[2, 4] / np.sqrt(Q[2, 2] * Q[4, 4]), np.sqrt(Q[2, 2] / Q4[2, 2]),
            solve(A[:, :4], 0.010 * mh)[2], solve(A, 0.010 * mh)[2], wrong[0], solve(A, wrong)[2])

print("mask  corr(h,Zw)  sigma_h ratio  dh fixed  dh estimated | mapping error at mask  dh   [mm]")
for mask in (3, 5, 7, 10, 15, 20):
    r = height_effects(mask)
    print(f"{mask:3d} {r[0]:10.2f} {r[1]:12.1f} {1000 * r[2]:12.1f} {1000 * r[3]:10.1f} {1000 * r[4]:18.1f} {1000 * r[5]:12.1f}")
```

```text
mask  corr(h,Zw)  sigma_h ratio  dh fixed  dh estimated | mapping error at mask  dh   [mm]
  3      -0.83          1.8         31.7        1.4              -75.4          5.9
  5      -0.85          1.9         30.9        0.9              -26.5          3.8
  7      -0.88          2.1         29.8        0.6              -11.7          2.6
 10      -0.91          2.4         28.0        0.4               -4.5          1.7
 15      -0.94          3.0         24.9        0.2               -1.4          0.9
 20      -0.96          3.7         22.1        0.1               -0.6          0.6
```

Tablo, troposfer ile yükseklik arasındaki ilişkinin temel gerçeklerini içeriyor:

* `dh fixed` sütunu: **Zenit gecikmesindeki 10 mm'lik bir hata, gecikme kestirilmezse yüksekliği 22 ile 32 mm arasında kaydırır.** Alışılmış yükseklik açısı sınırlarında çarpan yaklaşık 3'tür. Modellenen gecikme fazla küçükse yükseklik fazla büyük çıkar.
* `dh estimated` sütunu: $Z_w$ kestirilirse geriye 2 mm'den az kalır. Bu kalan, hidrostatik ve ıslak mapping fonksiyonları arasındaki farktan gelir.
* `sigma_h ratio` sütunu: bunun bedeli. Ek bilinmeyen yüzünden yüksekliğin standart sapması 7° sınırıyla iki katına çıkar, 20° sınırıyla 3.7 ile çarpılır.
* Son iki sütun: Mapping fonksiyonundaki bir hata her durumda yüksekliğe geçer. Kestirim burada işe yaramaz, çünkü parametrenin biçimi buna uymaz. Bu örnekte 5° yükseklik açısındaki eğik hatanın yaklaşık yedide biri yüksekliğe ulaşır. Sınır ne kadar düşükse durum
  o kadar kötüdür. İyi mapping fonksiyonları bu yüzden önemlidir ([Davis vd., 1985][davis-1985]).

Her epokun kendi yüksekliğinin olduğu kinematik konum belirlemede bu ayrım, filtrenin önceki epoklardan taşıdığı $Z_w$ değerine dayanır. Birkaç kilometrelik bağıl konum belirlemede iki istasyonun gecikmeleri neredeyse eşittir ve birbirini götürür ([18. bölüm](18-baselines.md)); istasyonların *yükseklik* farkından
gelen kısım ise kalır ve modellenmelidir.

## 9.12 Modeller ne kadar iyi?

pygnsslab ile ölçülen sonuçlar: Dünya'daki yaklaşık 300 istasyonda her modelin ZTD değeri, 2025 yılının kasım ve temmuz aylarında birer hafta boyunca, CODE analiz merkezinin GNSS verilerinden kestirdiği ZTD ile saatte bir karşılaştırıldı ([Dach vd., 2026][dach-2026]) (docs/troposphere.md).

| model | RMS kasım [mm] | RMS temmuz [mm] | ortalama fark kasım / temmuz [mm] |
|---|---:|---:|---:|
| VMF3, grid | 12.3 | 15.3 | +1.2 / +1.2 |
| VMF3, istasyon bazında | 10.8 | 12.8 | +2.2 / +1.5 |
| GPT3 | 40.3 | 41.9 | +3.0 / −7.8 |
| GPT2w | 40.3 | 42.0 | +3.1 / −7.9 |
| standart atmosfer | 103.4 | 129.1 | −41.9 / −92.7 |

İklim modelleri standart atmosferden üç kat daha iyidir; hava tahmin modeli de onlardan üç kat daha iyidir. GPT3'te geriye kalan 4 cm, hava durumudur. Bu modelin gradyanları da ([Landskron ve Böhm, 2018b][landskron-bohm-2018b]) gerçek gradyanların yalnızca bir kısmını açıklar: CODE'un kestirdiği gradyanlarla korelasyonları 0.44 ve 0.30'dur; hava tahmin modelinin gradyanlarında bu değerler 0.69 ve 0.66'dır.

Bunun ne kadarı konuma ulaşır? 12 istasyonda 14 gün boyunca, $Z_w$ ve gradyanların kestirildiği günlük statik çözümlerde yüksekliğin RMS hatası şöyleydi:

| model | sınır 3° [mm] | sınır 7° [mm] |
|---|---:|---:|
| VMF3, grid | 3.9 | 3.8 |
| GPT3 | 5.3 | 4.5 |
| GPT2w | 5.3 | 4.6 |
| standart atmosfer, Niell | 5.0 | 4.4 |

Bu, önceki kısımdaki simülasyonu doğruluyor. Zenitteki 10 cm'lik bir hatayı (standart atmosfer) kestirilen parametre soğurur. Farkı yaratan mapping fonksiyonudur. Ampirik fonksiyonlarla 3° ile 7° arasındaki ölçüler zarar verir; VMF3 ile vermez.

Basınçla ilgili son bir not. VMF3'ün hidrostatik gecikmeleri, aynı basınç için (9.11) formülünün verdiğinden %0.11 daha büyüktür (docs/atmosphere.md). Bu tam olarak 9.2 kısmındaki iki $k_1$ değeri arasındaki farktır. Konum belirlemede önemi yoktur, çünkü $Z_w$ onu soğurur. Aranan su buharıysa bu 2.5 mm'lik bir sistematik hatadır.

## 9.13 Sık yapılan hatalar

* **"Kuru" ile "hidrostatik" aynı şeydir.** Değildir. Hidrostatik kısım buharın ağırlığını da içerir. $e/T$ teriminin çarpanı (9.4)'te 64.8 K/hPa, (9.6)'da ise 16.5 K/hPa değerindedir. 15 cm'lik bir ıslak gecikmede bu 5 mm eder.
* **İstasyondaki basınç yerine deniz seviyesindeki basınç.** Hava raporları basıncı deniz seviyesine indirger. 500 m yükseklikte bu 60 hPa, yani 14 cm gecikme eder.
* Standart atmosferde **deniz seviyesinden yükseklik yerine elipsoit yüksekliği.** İkisi arasındaki fark 100 m'yi bulabilir, bu da 12 hPa demektir.
* **Yükseklik indirgemesini enterpolasyondan sonra yapmak.** Dağlık yerlerde bunun bedeli santimetrelerdir (9.9 kısmı).
* **Residual küçükse troposfer iyidir.** Zenit gecikmesindeki bir hatayı yükseklik ve saat, residual'larda neredeyse hiç iz bırakmadan soğurur.
* **Alçak uydu ne kadar çoksa o kadar iyidir.** Ancak mapping fonksiyonu yeterince iyiyse.

## Özet

* Hava, bütün frekanslarda kodu ve fazı aynı miktarda geciktirir: zenitte 2.3 m, 5° yükseklik açısında bunun yaklaşık on katı.
* Refraktivite $N=k_1P_d/T+k_2e/T+k_3e/T^2$, toplam yoğunlukla orantılı bir hidrostatik kısma ve $k_2'=k_2-k_1M_w/M_d$ katsayılı bir ıslak kısma ayrılır.
* Hidrostatik zenit gecikmesi yüzey basıncından çıkar: $\text{ZHD}=0.0022768 P_0/(1-0.00266\cos2\varphi-0.28\times10^{-6}h)$; 1 hPa 2.3 mm eder.
* Islak zenit gecikmesi (0 ile 40 cm arası) yerdeki verilerden birkaç santimetreden daha iyi hesaplanamaz. Random walk olarak kestirilir.
* Mapping fonksiyonları $\sin E$ cinsinden sürekli kesirlerdir. İlk katsayı kabaca atmosferin ölçek yüksekliğinin Dünya'nın yarıçapına bölümüdür. VMF bu katsayıyı bir hava tahmin modelinden alır.
* Gradyanlar atmosferin eğikliğini betimler; mapping fonksiyonları $1/(\sin E\tan E+C)$ biçimindedir.
* Gecikme, yükseklik ve saat birbiriyle güçlü korelasyonludur. Kestirilmeyen bir zenit hatası yüksekliğe yaklaşık 3 çarpanıyla geçer. Bunları birbirinden ayırmak için alçak uydular gerekir.

## Alıştırmalar

**9.1** 47° enlemde, 560 m yükseklikteki bir antenin yanındaki barometre 948.3 hPa gösteriyor. ZHD'yi hesaplayın. Barometre 2 hPa yanlışsa ZHD ne kadar değişir?

**9.2** Refraktivite, $N_0=273$ ve $H=8.4$ km ile $N=N_0e^{-h/H}$ biçiminde azalıyor. Zenit gecikmesini hesaplayın. 20 km'nin üzerindeki katmanın payı ne kadardır?

**9.3** Bir istasyon 1500 m yüksekliktedir; en yakın grid noktası 900 m'dedir ve orada ZHD = 2.080 m, ZWD = 0.120 m'dir. İki gecikmeyi de istasyona indirgeyin (enlem 46°).

**9.4** Yükseklikle doğrusal azalan bir sıcaklık, $T=T_0-\beta h$, ve (9.16) buhar profili için $\kappa=R_d\beta/g_m$ olmak üzere $1/T_m = \frac{1}{T_0} \frac{\lambda+1}{\lambda+1-\kappa}$ olduğunu gösterin. $T_0=288.15$ K ve $\lambda=3$ için $T_m$ değerini hesaplayın ve 9.6 kısmındaki örnekle karşılaştırın. $k_2'$ içeren küçük terim atılırsa, bu sıcaklıkta hangi $\lambda$ üssü (9.19) formülünü Saastamoinen'in (9.20) formülüne eşit kılar?

**9.5** Tek noktadan konum belirlemede çoğu zaman basit $m(E)=1.001/\sqrt{\sin^2E+0.002001}$ fonksiyonu kullanılır. Biçimini (9.24) ile açıklayın. Sabit hangi etkin yüksekliğe karşılık gelir? Fonksiyonu 5° ve 10° yükseklik açılarında $1/\sin E$ ile ve 9.7 kısmındaki ışın izleme değerleriyle karşılaştırın.

**9.6** Bir antenin yüksekliği, zenit gecikmesi kestirilmeden her epokta belirleniyor. Bir hava cephesi geçiyor ve ZWD üç saatte 4 cm artıyor, model ise sabit kalıyor. Yüksekliğin zaman serisi ne gösterir?

**9.7** (zor) $I_n(t)=\int_t^\infty \frac{(u-t)^n}{n!} e^{-u^2}du$ olarak tanımlayın. (a) $I_{-1}(t)=e^{-t^2}$ olmak üzere, $2n I_n = I_{n-2}-2t I_{n-1}$ olduğunu kısmi integrasyonla gösterin. (b) Bundan yola çıkarak 9.7 kısmındaki $\sqrt\pi e^{t^2}\mathrm{erfc}(t)$ sürekli kesrini türetin.

**9.8** (Bilgisayar) `height_effects` fonksiyonunu iki gradyanla genişletin. 0.5 mm'lik bir kuzey gradyanını simüle edin; gradyanlar kestirilerek ve kestirilmeden, 5°, 10° ve 20° sınırları için kuzey bileşeninin ve yüksekliğin hatasını belirleyin.

## Nerede kullanılıyor

* `pygnsslab.models.troposphere`: `standard_atmosphere` (9.13, 9.14), `saastamoinen_zhd` (9.11), `saastamoinen_zwd` (9.20), `niell_mapping` (9.27, 9.29, 9.30), $C=0.0032$ ile `gradient_mapping` ve `chen_herring_mapping` (9.36), `simple_mapping` (alıştırma 9.5, tek noktadan konum belirleme için).
* `pygnsslab.models.gpt`: `GPT2w`, `GPT3` (9.32, bilineer enterpolasyon, basınç indirgemesi), `askne_nordius_zwd` (9.19), `vmf1_mapping`.
* `pygnsslab.models.vmf3`: `VMF3Grid` ve `VMF3Sites` (9.9 kısmı), `vmf3_mapping`, `vmf3_bc`, `gradient_delay`. Bütün hassas değerlendirmelerde (`pygnsslab.pipeline`) varsayılan model VMF3'tür; model verilmeden doğrudan çağrılan bir hesap motoru `NiellModel` kullanır.
* PPP hesap motorları $Z_w$ büyüklüğünü $q=10^{-4}\ \text{m}/\sqrt{\text s}$ ile, statik modda iki gradyanı da $10^{-5}\ \text{m}/\sqrt{\text s}$ ile random walk olarak kestirir. PPP'nin yükseklik açısı sınırı varsayılan olarak 7°'dir.
* Basitleştirmeler: Standart atmosfer elipsoit yüksekliğiyle hesaplanır; ıslak gecikme yükseklikte 2 km'lik sabit bir ölçek yüksekliğiyle taşınır; bulut ve yağmurun yol açtığı gecikmeler ihmal edilir.

## Okuma önerileri

* [Saastamoinen (1972)][saastamoinen-1972]: zenit gecikmelerinin klasik türetilişi.
* [Davis vd. (1985)][davis-1985]: hidrostatik ve ıslak kısma ayırma ve mapping hatalarının etkisi.
* [Marini (1972)][marini-1972]: sürekli kesir.
* [Niell (1996)][niell-1996], [Boehm vd. (2006)][boehm-2006], [Landskron ve Böhm (2018a)][landskron-bohm-2018a]: burada kullanılan mapping fonksiyonlarının üç kuşağı; gridlerin kullanımı için [Kouba (2008)][kouba-2008].
* [Askne ve Nordius (1987)][askne-nordius-1987]: yerdeki verilerden ıslak gecikme. [Böhm vd. (2015)][bohm-2015]: GPT2w.
* [Chen ve Herring (1997)][chen-herring-1997], [Landskron ve Böhm (2018b)][landskron-bohm-2018b]: yatay gradyanlar.
* [Thayer (1974)][thayer-1974], [Rüeger (2002)][rueger-2002]: refraktivitenin sabitleri.
* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: atmosfer üzerine de bir bölümü olan el kitabı.

[askne-nordius-1987]: appendix-e-bibliography.md#askne-nordius-1987
[bevis-1992]: appendix-e-bibliography.md#bevis-1992
[boehm-2006]: appendix-e-bibliography.md#boehm-2006
[bohm-2015]: appendix-e-bibliography.md#bohm-2015
[chen-herring-1997]: appendix-e-bibliography.md#chen-herring-1997
[dach-2026]: appendix-e-bibliography.md#dach-2026
[davis-1985]: appendix-e-bibliography.md#davis-1985
[kouba-2008]: appendix-e-bibliography.md#kouba-2008
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[landskron-bohm-2018a]: appendix-e-bibliography.md#landskron-bohm-2018a
[landskron-bohm-2018b]: appendix-e-bibliography.md#landskron-bohm-2018b
[marini-1972]: appendix-e-bibliography.md#marini-1972
[niell-1996]: appendix-e-bibliography.md#niell-1996
[rueger-2002]: appendix-e-bibliography.md#rueger-2002
[saastamoinen-1972]: appendix-e-bibliography.md#saastamoinen-1972
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[thayer-1974]: appendix-e-bibliography.md#thayer-1974
[us-standard-atmosphere-1976]: appendix-e-bibliography.md#us-standard-atmosphere-1976
