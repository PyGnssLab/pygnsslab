# 8. Gözlem denklemleri ve kombinasyonlar

Ölçü bir sayıdır. *Gözlem denklemi* bu sayının, onu etkileyen her şeye nasıl bağlı olduğunu söyler: bilmek istediğimiz konuma, ama aynı zamanda istemediğimiz halde kaçınamadığımız saatlere, atmosfere, antenlere ve elektroniğe. Sonraki bölümlerdeki yöntemlerin hepsi aynı birkaç denklemi ele almanın
farklı yollarıdır. Bu bölümde denklemleri [6. bölümden](06-signals.md) (alıcının ne ölçtüğü) ve [7. bölümden](07-orbits.md) (uydunun nerede olduğu) yola çıkarak adım adım türetiyoruz. Ardından ölçülerin, istenmeyen terimler yok olacak biçimde nasıl birleştirileceğini, bunun neye mal olduğunu ve hangi büyüklüklerin
birbirinden hiçbir zaman ayrılamayacağını gösteriyoruz. Bu son soru, milimetre doğruluğunun anahtarı olan ambiguity'leri anlamaya götürür.

## 8.1 Pseudorange denklemi

### İki saat okumasından bir uzaklığa

Alıcı pseudorange'i iki saat okumasından oluşturur (6.17):

```math
P = c\,(\tilde t_r-\tilde t^{\,s}) .
```

İki saat de yanlıştır. $t_r$ gerçek alınma anı, $t_e$ gerçek gönderilme anı olsun; "gerçek" burada sistem zamanına (GPS zamanına) göre demektir. Bir saatin gösterdiği değer, gerçek zaman artı saat hatasıdır. Kabulümüze göre pozitif hata, saatin ileri olduğu anlamına gelir:

```math
\tilde t_r = t_r+dt_r, \qquad \tilde t^{\,s} = t_e+dt^s .
\tag{8.1}
```

Bunu yerine koyup terimleri düzenliyoruz:

```math
P = c\,(t_r-t_e) + c\,(dt_r-dt^s) .
\tag{8.2}
```

İlk terim, gerçek yolculuk süresinin $c$ ile çarpımıdır. Sinyal boş uzayda düz bir çizgi boyunca gitseydi bu terim şu geometrik uzaklığa eşit olurdu:

```math
\rho = \lvert\mathbf r^s(t_e)-\mathbf r_r(t_r)\rvert
\tag{8.3}
```

Burada uydunun konumu gönderilme anındaki konumdur ve alınma anının koordinat çerçevesine döndürülmüştür (7.38). Gerçekte sinyal geç kalır, çünkü atmosfer ve Dünya'nın çekim alanı onu yavaşlatır:

```math
c\,(t_r-t_e) = \rho+T+\mu_jI+\delta_{\text{rel}} .
\tag{8.4}
```

$T$, atmosferin elektrikçe nötr alt kısmı olan troposferdeki gecikmedir. $\mu_jI$ ise atmosferin iyonlaşmış üst kısmı olan iyonosferdeki gecikmedir. $I$ birinci frekans için tanımlanır; $j$ frekansında $\mu_j = (f_1/f_j)^2$ kat büyüktür. $\delta_{\text{rel}}$ küçük bir görelilik gecikmesidir (8.4 kısmı).

Bir etki daha var. Saat okuması antende yapılmaz. Sinyal, gönderilmeden önce uydudaki, ölçülmeden önce de alıcıdaki kablolardan, filtrelerden ve yükselteçlerden geçer. Bunların yol açtığı **kod bias'ları** $b^s_j$ ve $b_{r,j}$ her sinyal için farklıdır. Gürültü ve multipath'i içeren $\varepsilon$ ile birlikte
**pseudorange'in gözlem denklemini** elde ederiz ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 19. bölüm):

```math
P_j = \rho+c\,(dt_r-dt^s)+T+\mu_jI+b_{r,j}+b^s_j+\varepsilon_{P,j} .
\tag{8.5}
```

Bu denklem bir alıcı, bir uydu, bir frekans ve bir epok içindir. Aslında her büyüklük $r$, $s$ ve $t$ indislerini taşımalıdır; anlamın açık olduğu yerlerde bunları yazmıyoruz.

### İnce bir nokta: dosyadaki zaman hangi zamandır?

Ölçü dosyasındaki zaman $t_r$ değil, alıcı saatinin gösterdiği $\tilde t_r$ değeridir. (7.36)'da gördüğümüz gibi, gönderilme anını pseudorange'den hesaplarsak uydu için alıcı saat hatası yok olur. *Hareketli* bir alıcıda ise geriye bir şey kalır: konum $\tilde t_r-dt_r$ anına aittir. Hız 20 m/s, saat hatası
10 ms ise bu 20 cm'lik bir fark demektir. Bu fark, konumlar başka bir sensörünkilerle karşılaştırılırken ve saati ayarlanmayan alıcılarla bağıl konumlamada önem kazanır ([18. bölüm](18-baselines.md)).

## 8.2 Taşıyıcı faz denklemi

### Osilatör bir saattir

Saat, bir osilatör ile bir sayaçtan oluşur. Sayaç çevrimleri (cycle) sayar ve $f$ çevrim sonra "bir saniye" der. Tersinden söylersek: osilatörün çevrim cinsinden fazı, saat okumasının nominal frekansla çarpımıdır. Alıcı ve uydu için şunu yazarız:

```math
\phi_r(t_r) = f\,\tilde t_r+\phi_{r,0} , \qquad \phi^s(t_e) = f\,\tilde t^{\,s}+\phi^s_0 ,
\tag{8.6}
```

Buradaki sabitler bilinmeyen başlangıç fazlarıdır.

Dalga, uydunun fazını beraberinde taşır: alıcı, alınma anında uydunun gönderilme anındaki fazını görür. Alıcı kendi fazı ile gelen faz arasındaki farkı, yani *vuru fazını* (beat phase) ölçer. Çevrimin kesirli kısmını ölçebilir ve başlangıçtan itibaren tam çevrimleri sayabilir; ama ondan önce kaç çevrim bulunduğunu
bilemez. Bu yüzden denkleme bilinmeyen bir $N$ tam sayısı eklenir:

```math
\phi = \phi_r(t_r)-\phi^s(t_e)+N = f\,(\tilde t_r-\tilde t^{\,s})+N+\phi_{r,0}-\phi^s_0 .
\tag{8.7}
```

Bunu pseudorange ile karşılaştırın. Saat okumalarının aynı farkı burada da var! Dalga boyuyla çarparsak, $\lambda f = c$ olduğundan metre cinsinden faz şöyle olur:

```math
L = \lambda\phi = c\,(\tilde t_r-\tilde t^{\,s})+\lambda N+\lambda(\phi_{r,0}-\phi^s_0) .
```

Demek ki faz denklemi, üç nokta dışında pseudorange denkleminin aynısıdır.

### Üç fark

**1. Ambiguity.** $\lambda N$ terimi. Alıcı sinyali kaybetmediği sürece sabittir.

**2. İyonosferin işareti.** Hızın frekansa bağlı olduğu bir ortamda dalganın tepeleri (*faz*) ile dalganın üzerine yazılmış bilgi (*kod*) farklı hızlarla ilerler. İyonosferde fazın kırılma indisi çok iyi bir yaklaşıklıkla $n = 1-K/f^2$ biçimindedir. Buradaki pozitif $K$, serbest elektron yoğunluğuyla
orantılıdır ([10. bölüm](10-ionosphere.md) bunu türetir). Modülasyon ise $n_g = n+f dn/df$ kırılma indisiyle ilerler (bu da 10. bölümde). Türev $dn/df = 2K/f^3$ olduğundan şunu buluruz:

```math
n_g = 1-\frac{K}{f^2}+\frac{2K}{f^2} = 1+\frac{K}{f^2} .
\tag{8.8}
```

Kod gecikir ($n_g>1$), faz ise aynı miktarda *öne geçer* ($n<1$). Dalga tepelerinin ışıktan hızlı olması sizi rahatsız etmesin: bir dalga tepesi bilgi taşımaz. Troposferde kırılma indisi bu frekans aralığında frekansa bağlı değildir; kod ve faz eşit gecikir.

**3. Bias'lar ve wind-up.** Başlangıç fazları ile elektronikteki gecikmeler, **faz bias'ları** $\beta_{r,j}$ ve $\beta^s_j$ içinde toplanır. Bir antenin kendi ekseni etrafında dönmesi, dairesel polarize bir sinyalin fazını dönme açısı kadar değiştirir. Çevrim cinsinden $\omega$ ile gösterdiğimiz bu **wind-up** etkisi [11. bölümün](11-antennas.md) konusudur.

**Taşıyıcı fazın gözlem denklemi** şöyledir:

```math
L_j = \lambda_j\phi_j = \rho+c\,(dt_r-dt^s)+T-\mu_jI+\lambda_jN_j+\lambda_j\omega+\beta_{r,j}+\beta^s_j+\varepsilon_{L,j} .
\tag{8.9}
```

(8.5) ile (8.9)'u yan yana koyun. Bu denklem çifti bütün kitabın en önemli formülüdür.

İşaretler üzerine bir not. Ölçü dosyalarında da geçerli olan bu kabulde, uzaklık büyüdükçe faz da büyür ([Romero, 2020][romero-2020], 4.3 kısmı). $N$'nin işareti bir tanım meselesidir, çünkü $N$ herhangi bir tam sayıdır. Bazı eski kitaplar fazı ters işaretle tanımlar.

## 8.3 Doppler denklemi

Doppler kayması, çevrim cinsinden fazın değişim hızının eksi işaretlisidir (6.15): $D_j = -\dot\phi_j$. (8.9)'un zamana göre türevini alıyoruz. Ambiguity ve bias'lar sabit olduğu için yok olur:

```math
-\lambda_jD_j = \dot\rho+c\,(\dot{dt}_r-\dot{dt}{}^s)+\dot T-\mu_j\dot I+\varepsilon_D .
\tag{8.10}
```

Uzaklığın değişim hızı $\rho^2 = (\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)$ eşitliğinden çıkar. Türev alınca $2\rho\dot\rho = 2(\mathbf r^s-\mathbf r_r)\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r)$ elde edilir, dolayısıyla:

```math
\dot\rho = \mathbf u\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r), \qquad \mathbf u = \frac{\mathbf r^s-\mathbf r_r}{\rho} .
\tag{8.11}
```

Uydunun hareketi biliniyorsa bilinmeyenler alıcının hızı ile alıcı saatinin kayma hızıdır (drift). Pseudorange ile konumlamadaki gibi yine dört bilinmeyen vardır ([Kaplan ve Hegarty, 2017][kaplan-hegarty-2017], 2.6 kısmı). Atmosferin değişimi küçüktür, saniyede birkaç milimetre kadardır. [13. bölüm](13-single-point-positioning.md) hızları (8.10) ile hesaplar.

## 8.4 Bütün terimler ve büyüklükleri

| terim | büyüklük | nasıl ele alınır | bölüm |
|---|---|---|---|
| uzaklık $\rho$ | 19 000 ile 42 000 km arası | bilinmeyen konumu içerir | 7 |
| alıcı saati $c dt_r$ | 300 km'ye (1 ms) kadar, çoğunlukla çok daha küçük | kestirilir | [13](13-single-point-positioning.md) |
| uydu saati $c dt^s$ | 300 km'ye kadar | yayın saatleri veya hassas saatler | 7 |
| saatin periyodik görelilik terimi | 15 m'ye kadar | formül (7.33), (7.34) | 7 |
| yolculuk süresinde Dünya'nın dönmesi | 40 m'ye kadar | $\rho$ içinde, denklem (7.38) | 7 |
| iyonosfer $I$ | 1 ile 100 m arası | model, kombinasyon veya kestirim | [10](10-ionosphere.md), [16](16-uncombined-ppp.md) |
| troposfer $T$ | zenitte 2.3 m, 5° yükseklik açısında 25 m | model, ayrıca kestirim | [9](09-troposphere.md) |
| uydunun anten ofsetleri | 0.5 ile 3 m arası | kalibrasyon değerleri | [11](11-antennas.md) |
| kod bias'ları | 10 m'ye kadar | yayın grup gecikmeleri, bias dosyaları veya kestirim | bu bölüm |
| alıcı anteni | 15 cm'ye kadar | kalibrasyon değerleri | [11](11-antennas.md) |
| katı Yer gelgitleri | 30 cm'ye kadar | model | [12](12-tides.md) |
| okyanus gelgiti yüklemesi | kıyıda birkaç cm'ye kadar | model | [12](12-tides.md) |
| kutup gelgiti | 2 cm'ye kadar | model | [12](12-tides.md) |
| phase wind-up $\lambda\omega$ | birkaç dm'ye kadar | model | [11](11-antennas.md) |
| görelilik gecikmesi $\delta_{\text{rel}}$ | 1.3 ile 1.9 cm arası | formül (8.13) | bu bölüm |
| ambiguity $\lambda N$ | her büyüklükte olabilir | kestirilir, tam sayıya sabitlenir | [15](15-precise-point-positioning.md) ile [19](19-ppp-ar.md) arası |
| faz bias'ları | bir çevrimden küçük | bias dosyaları, farklar | [19](19-ppp-ar.md) |
| kodun multipath'i, fazın multipath'i | metrelere kadar, birkaç cm'ye kadar | ağırlıklar, uzun ölçü süresi, iyi nokta seçimi | [11](11-antennas.md) |
| kodun gürültüsü, fazın gürültüsü | 0.1 ile 1 m arası, 1 ile 3 mm arası | ağırlıklar | [6](06-signals.md) |

![Bütün terimlerin büyüklükleri, logaritmik ölçekte](figures/ch08-magnitudes.svg)

*Gözlem denklemindeki terimlerin tipik büyüklükleri (mertebe olarak). En büyük terim ile en küçük terim arasında on mertebeden fazla fark vardır. İstediğimiz doğruluktan büyük olan her şey modellenmeli, kestirilmeli veya yok edilmelidir.*

Gelgitler ve anten ofsetleri (8.5) ve (8.9)'da ayrı terimler olarak görünmez, çünkü konumlara aittirler: $\rho$ uzaklığı, ölçü anında iki antenin elektriksel merkezleri arasındadır.

### Sinyalin görelilik gecikmesi

Genel göreliliğe göre ışık, uzaktan bakıldığında, bir kütlenin yanından boş uzaydakinden daha yavaş geçer: Dünya'dan $r$ uzaklığındaki koordinat hızı $c (1-2GM/(c^2r))$ kadardır. Bunu burada türetmiyoruz. (Etkinin yarısı çekim alanında zamanın daha yavaş akmasından, öteki yarısı uzayın eğriliğinden gelir.) Bu durumda ek
yol, ışın boyunca alınan şu integraldir:

```math
\delta_{\text{rel}} = \frac{2GM}{c^2}\int_{\text{alıcı}}^{\text{uydu}}\frac{dl}{r} .
\tag{8.12}
```

Bu integrali çözebiliriz. $q$, ışının izlediği doğrunun Dünya'nın merkezine en kısa uzaklığı olsun; $l$'yi de bu en yakın noktadan başlayarak sayalım. O zaman $r = \sqrt{l^2+q^2}$ olur ve $1/\sqrt{l^2+q^2}$ fonksiyonunun bir ilkeli $\ln(l+\sqrt{l^2+q^2}) = \ln(l+r)$ ifadesidir. Demek ki integral $\ln\frac{l^s+r^s}{l_r+r_r}$ değerindedir; $r^s$ ve $r_r$
uydunun ve alıcının Dünya'nın merkezine uzaklıklarıdır. $l$'den kurtulmak daha kullanışlıdır. $A = l^s+r^s$ ve $B = l_r+r_r$ diyelim. $r^2-l^2 = q^2$ eşitliğinden $r^s-l^s = q^2/A$ ve $r_r-l_r = q^2/B$ çıkar. $\rho = l^s-l_r$ ile şunu elde ederiz:

```math
\frac{r^s+r_r+\rho}{r^s+r_r-\rho} = \frac{A+q^2/B}{B+q^2/A} = \frac{(AB+q^2)/B}{(AB+q^2)/A} = \frac AB .
```

Buradan **Shapiro gecikmesinin** alışılmış biçimi çıkar ([Petit ve Luzum, 2010][petit-luzum-2010], 11. bölüm):

```math
\delta_{\text{rel}} = \frac{2GM}{c^2}\,\ln\frac{r^s+r_r+\rho}{r^s+r_r-\rho} .
\tag{8.13}
```

$2GM/c^2$ çarpanı 8.9 mm'dir. GPS için gecikme, zenitteki bir uyduda 12.7 mm, ufuktakinde 18.7 mm'dir. Ortak kısım alıcı saatinin içinde kaybolur. 6 mm'lik değişim ise göz ardı edilirse yüksekliği değiştirir.

## 8.5 Kod bias'ları ve içinde saklandıkları saat

### Ne ölçülebilir?

(8.5)'e yeniden bakın: uydu saati ile uydu bias'ı yalnız $-c dt^s+b^s_j$ birleşimi içinde görünür. Bunları kimse ayıramaz. Bütün uydu saatleri 1 ns daha ileri, bütün bias'lar da 30 cm daha büyük olsaydı ölçülerin hepsi aynı kalırdı. Aynı şey alıcı için de geçerlidir.

*Ölçülebilen* şey sinyaller arasındaki farklardır. Aynı frekansta iki kodun farkı alınınca uzaklık, saatler ve atmosfer yok olur. İki farklı frekansta ise iyonosfer kalır ve bilinmesi gerekir. Bu **diferansiyel kod bias'larına** (differential code bias) DCB veya DSB denir (*differential signal bias*; [Schaer, 2018][schaer-2018], 6.3 kısmı; [Villiger vd., 2019][villiger-2019]):

```math
\text{DSB}^s_{12} = b^s_1-b^s_2 .
\tag{8.14}
```

### Saat bir kombinasyona aittir

Uydu saatlerini hesaplayan analiz merkezleri iki kodun ionosphere-free kombinasyonunu kullanır ([Kouba, 2015][kouba-2015], 5.3.4 kısmı). Bir sonraki kısımdan öne alarak söyleyelim: bu kombinasyon $P_{IF} = \alpha_1P_1+\alpha_2P_2$ biçimindedir ve $\alpha_1+\alpha_2 = 1$ koşulunu sağlar. İçindeki bias $b^s_{IF} = \alpha_1b^s_1+\alpha_2b^s_2$ olur. Bu bias saatten ayrılamaz; dolayısıyla uydu saati diye yayımlanan şey gerçekte şudur:

```math
c\,dt^s_{IF} = c\,dt^s-b^s_{IF} .
\tag{8.15}
```

Bu durum şöyle ifade edilir: saatler, örneğin `C1W` ve `C2W` kodlarının ionosphere-free kombinasyonuna *dayanır*. Tam olarak bu iki kodu bu kombinasyonda kullanan birinin hiçbir uydu bias'ına ihtiyacı yoktur.

Peki ya ötekiler? (8.15)'i birinci kod için (8.5)'e koyun. Uydudan geriye şu kalır:

```math
-c\,dt^s+b^s_1 = -c\,dt^s_{IF}+(b^s_1-b^s_{IF}) .
```

$1-\alpha_1 = \alpha_2$ ve $1-\alpha_2=\alpha_1$ eşitlikleriyle şunu buluruz:

```math
\begin{aligned}
\text{OSB}^s_1 &= b^s_1-b^s_{IF} = \alpha_2\,(b^s_1-b^s_2) = \alpha_2\,\text{DSB}^s_{12} , \\
\text{OSB}^s_2 &= b^s_2-b^s_{IF} = -\alpha_1\,\text{DSB}^s_{12} .
\end{aligned}
\tag{8.16}
```

Bunlar **sinyale özgü bias'lardır** (observable-specific bias, OSB). Gerçek gecikmeler değil, saate göre gecikmelerdir. Tanım gereği $\alpha_1\text{OSB}_1+\alpha_2\text{OSB}_2 = 0$ olur. İlk satırı tanıdınız mı? Navigasyon mesajındaki grup gecikmesidir (7.35): $\text{OSB}_1 = c T_{GD}$.

Kullanım kuralı basittir ([Schaer, 2018][schaer-2018]): **bir OSB, tam olarak o sinyalin ölçüsünden çıkarılır**:

```math
P_j^{\text{düzeltilmiş}} = P_j-\text{OSB}^s_j .
\tag{8.17}
```

Bundan sonra uydunun bütün kodları aynı saate dayanır ve kullanıcı bunları dilediği gibi birleştirebilir. OSB'nin eski fark bias'larına üstünlüğü buradadır. Elinizde farkları veren bir dosya varsa, ölçülen sinyalden saatin sinyallerine giden bir zincir bulmanız gerekir. Örneğin alıcı `C1C` veriyor, saatler ise `C1W` koduna dayanıyorsa,
`C1C` $-$ DSB(`C1C`,`C1W`) değeri `C1W` yerine geçer.

Bir serbestlik daha var. *Bütün* uyduların bias'larına bir sabit ekleyip aynı sabiti alıcının bias'ından çıkarmak hiçbir şeyi değiştirmez. Analiz merkezleri bunu bir koşulla belirler; örneğin bir uydu sistemindeki bütün uyduların ortalaması sıfır alınır ([Schaer, 1999][schaer-1999]).

(8.16)'yı ve $T_{GD}$ ile bağlantısını gerçek dosyalarla sınayalım. Dosyalardan biri analiz merkezi CODE'dan ([Dach vd., 2026][dach-2026]), öteki uyduların kendisinden geliyor:

```python
import numpy as np
from pygnsslab import io

c = 299792458.0
f1, f2, f5 = 1575.42e6, 1227.60e6, 1176.45e6
alpha1, alpha2 = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
day = np.datetime64("2024-04-09T01:00:00")
bias = io.read_bias("tests/data/COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz")
gps = io.read_rinex_nav("tests/data/BRDC00IGS_R_20241000000_02H_MN.rnx.gz")["G"]
sats = [s for s in bias.satellites() if gps.select(s, day) is not None]
o1, o2, oc = (np.array([bias.code_osb(s, name, day) for s in sats]) for name in ("C1W", "C2W", "C1C"))
tgd = np.array([gps["tgd"][gps.select(s, day)] for s in sats]) * c
print("satellite  OSB C1W  OSB C2W  OSB C1C   c TGD  [m]")
for i in range(4):
    print(f"{sats[i]:8s} {o1[i]:9.3f}{o2[i]:9.3f}{oc[i]:9.3f}{tgd[i]:9.3f}")
print(f"largest value of alpha1 OSB1 + alpha2 OSB2: {np.abs(alpha1 * o1 + alpha2 * o2).max() * 1000:.2f} mm")
print(f"OSB1 - alpha2 DSB12:                        {np.abs(o1 - alpha2 * (o1 - o2)).max() * 1000:.2f} mm")
print(f"mean of OSB C1W over all satellites:        {np.mean(o1):.3f} m")
print(f"OSB C1W - c TGD:                            mean {np.mean(o1 - tgd):.2f} m, scatter {np.std(o1 - tgd):.2f} m")
```

```text
satellite  OSB C1W  OSB C2W  OSB C1C   c TGD  [m]
G01          3.329    5.483    3.123    1.536
G02         -3.512   -5.784   -3.000   -5.305
G03          2.219    3.654    1.968    0.558
G04         -0.410   -0.676   -0.543   -1.396
largest value of alpha1 OSB1 + alpha2 OSB2: 0.11 mm
OSB1 - alpha2 DSB12:                        0.11 mm
mean of OSB C1W over all satellites:        0.000 m
OSB C1W - c TGD:                            mean 1.60 m, scatter 0.34 m
```

Koşul, dosyadaki yuvarlama ölçüsünde sağlanıyor. Navigasyon mesajının grup gecikmeleri OSB'lerle bir sabit ve 0.3 m'lik bir saçılma dışında uyuşuyor. Sabit, ortalama için yapılan kabulün farklı olmasından kaynaklanır. Alıcı saatine karışır ve zarar vermez.

**Faz bias'ları** da aynı biçimde ele alınabilir. Faz OSB'si, sinyalin faz ölçüsünden, ikisi de aynı birimdeyken çıkarılır. Dosyalar bias'ları nanosaniye olarak verir ($c$ ile çarpın); format fazlar için çevrim birimine de izin verir ($\lambda_j$ ile çarpın). Faz bias'ları sayesinde tek bir alıcıyla tam sayı ambiguity'ler elde edilebilir ([Schaer vd., 2021][schaer-2021]); bkz. [19. bölüm](19-ppp-ar.md).

**Dosyada ölçülen sinyal yoksa.** Alıcı `C1X` izliyor, dosyada ise yalnız `C1C` için bias bulunuyor olabilir. Bu bias'ı kullanabilir miyiz? İkisi de *aynı* sinyalin bileşenleriyse (veri, pilot veya ikisi birlikte) bias'ları hemen hemen aynıdır ve birini öteki yerine kullanmak kabul edilebilir. GPS'in C/A ve P(Y) kodları gibi farklı sinyallerse kabul edilemez: fark, uydular arasında bir metreyi bulur ([Kouba, 2015][kouba-2015], 5.3.4 kısmı). Fazlarda ise bir bandın bütün sinyalleri birbirine hizalanmıştır ([Romero, 2020][romero-2020], 5.2.12 kısmı)
(6.10 kısmı); dolayısıyla bunlardan herhangi birinin bias'ı kullanılabilir.

## 8.6 Doğrusal kombinasyonlar

### Genel teori

Aynı uydunun aynı epoktaki birkaç ölçüsünü alıyor, her birini bir sayıyla çarpıp topluyoruz ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 20. bölüm). Sonuç neye benzer? $L_c = \sum_ja_jL_j$ olsun. (8.9)'u terim terim yerine koyunca dört karakteristik büyüklük çıkar:

```math
\begin{aligned}
\text{geometri:}\quad & g = \sum_ja_j &&\text{terimi: } \rho+c(dt_r-dt^s)+T, \\
\text{iyonosfer:}\quad & q = \mp\sum_ja_j\mu_j &&\text{terimi: } I \ (-\text{ faz},\ +\text{ kod}), \\
\text{ambiguity:}\quad & \sum_ja_j\lambda_jN_j , && \\
\text{gürültü:}\quad & \sigma_c = \sigma\sqrt{\textstyle\sum_ja_j^2} &&\text{bütün } L_j \text{ için aynı } \sigma \text{ ve bağımsızlık varsa.}
\end{aligned}
\tag{8.18}
```

İki frekansla iki serbest sayımız olur: $a_1, a_2$. Yani iki istek yerine getirilebilir. İsteklerden biri her zaman ya $g=1$ (kombinasyon bir uzaklık gibi davranır) ya da $g=0$ (geometriden bağımsızdır) koşuludur. Geriye bir istek kalır.

Fazlar *çevrim* cinsinden, tam sayı çarpanlarla da birleştirilebilir: $\phi_c = i\phi_1+j\phi_2$. O zaman $iN_1+jN_2$ ambiguity'si bir tam sayıdır. Uzaklık $\delta$ kadar büyürse her faz $f\delta/c$ çevrim değişir. Demek ki kombinasyon, frekansı ve dalga boyu şöyle olan bir dalga gibi davranır:

```math
f_c = if_1+jf_2, \qquad \lambda_c = \frac{c}{if_1+jf_2} .
\tag{8.19}
```

Metre cinsinden $L_c = \lambda_c\phi_c$ olur. $\phi_1 = L_1f_1/c$ ile katsayıları buluruz:

```math
L_c = \frac{if_1L_1+jf_2L_2}{if_1+jf_2} .
\tag{8.20}
```

Katsayıların toplamı birdir. $f_2\mu_2 = f_1^2/f_2$ olduğundan iyonosferin çarpanı şöyledir:

```math
q = -\frac{if_1+jf_1^2/f_2}{if_1+jf_2} = -\frac{f_1}{f_2}\cdot\frac{if_2+jf_1}{if_1+jf_2} .
\tag{8.21}
```

### Ionosphere-free kombinasyon

İsteğimiz $g=1$ ve $q=0$:

```math
a_1+a_2 = 1, \qquad a_1+\mu_2a_2 = 0 .
```

İkinci denklemden $a_1 = -\mu_2a_2$ çıkar. Bunu birincide yerine koyunca $a_2 = 1/(1-\mu_2)$ bulunur. $\mu_2 = f_1^2/f_2^2$ ile sonuç şudur:

```math
\alpha_1 = \frac{f_1^2}{f_1^2-f_2^2}, \qquad \alpha_2 = -\frac{f_2^2}{f_1^2-f_2^2}, \qquad
P_{IF} = \alpha_1P_1+\alpha_2P_2, \quad L_{IF} = \alpha_1L_1+\alpha_2L_2 .
\tag{8.22}
```

GPS'in L1 ve L2 frekansları için $\alpha_1 = 2.546$ ve $\alpha_2 = -1.546$ olur. İyonosferin metrelerden onlarca metreye varan gecikmesi (yüksek mertebeden küçük terimler dışında, bkz. 10. bölüm) tamamen yok olmuştur. Hassas konumlamanın standart kombinasyonu budur. Bedeli gürültüdür: $\sqrt{2.546^2+1.546^2} = 2.98$, yani tek bir ölçününkinin üç katı. İki frekans
birbirinden uzak olmalıdır: L1 ve L5 için çarpan 2.59'dur.

### Geometry-free kombinasyon

İsteğimiz $g=0$. Farkı alıyoruz; işaretleri de iyonosfer pozitif girecek biçimde seçiyoruz:

```math
\begin{aligned}
P_{GF} &= P_2-P_1 = (\mu_2-1)I+(b_2-b_1)+\varepsilon , \\
L_{GF} &= L_1-L_2 = (\mu_2-1)I+\lambda_1N_1-\lambda_2N_2+(\lambda_1-\lambda_2)\omega+(\beta_1-\beta_2)+\varepsilon .
\end{aligned}
\tag{8.23}
```

İki frekansta eşit olan her şey yok olmuştur: uzaklık, saatler, troposfer, hatta alıcının hareketi. Geriye iyonosfer, fazın wind-up etkisi ve sabitler kalır. Kod, iyonosfer gecikmesini $I = P_{GF}/(\mu_2-1)$ ile çok gürültülü ama (bias'lar düzeltildikten sonra) mutlak olarak verir. Faz ise gecikmenin değişimini çok hassas verir. İyonosferin elektron
içeriği böyle ölçülür (10. bölüm ve [23. bölüm](23-atmosphere-sounding.md)). Bir cycle slip $L_{GF}$'yi aniden santimetrelerden desimetrelere varan miktarda değiştirir, iyonosfer ise yavaş değişir. Bu yüzden kombinasyon slip'leri bulmak için de kullanılır ([Blewitt, 1990][blewitt-1990]; [14. bölüm](14-data-quality.md)).

*Düzeye oturtma* (levelling) iki üstünlüğü birleştirir: faz eğrisi, koda olan ortalama farkı kadar kaydırılır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 39. bölüm):

```math
I(t) = \frac{1}{\mu_2-1}\Big[L_{GF}(t)+\big\langle P_{GF}-L_{GF}\big\rangle\Big] ,
\tag{8.24}
```

Buradaki açılı parantezler, slip içermeyen bir ark üzerinden alınan ortalamayı gösterir.

### Wide-lane ve narrow-lane

Bunlar çevrimlerin $i=1, j=-1$ ve $i=j=1$ ile kurulan kombinasyonlarıdır:

```math
L_{WL} = \frac{f_1L_1-f_2L_2}{f_1-f_2}, \quad \lambda_{WL} = \frac{c}{f_1-f_2}; \qquad
L_{NL} = \frac{f_1L_1+f_2L_2}{f_1+f_2}, \quad \lambda_{NL} = \frac{c}{f_1+f_2} .
\tag{8.25}
```

GPS L1/L2 için $\lambda_{WL}$ = 86.2 cm ve $\lambda_{NL}$ = 10.7 cm olur. **Wide-lane** kombinasyonunun dalga boyu uzundur. Komşu iki tam sayıdan doğru olanı, aralarında 19 cm yerine 86 cm varken seçmek daha kolaydır. Ambiguity'si $N_{WL} = N_1-N_2$ sayısıdır. Faz gürültüsü bakımından bir kazanç yoktur: gürültü metre cinsinden L1'dekinin 5.7 katıdır, dalga boyu ise yalnız 4.5 katı. Yine de her fazdaki 3 mm, wide-lane'de 17 mm eder ve bu hâlâ yalnızca 0.02 çevrimdir. Kazanç bütün öteki hatalardadır.
Uzaklıktaki, troposferdeki veya koddaki bir hata metre cinsinden L1'deki kadardır, dolayısıyla çevrim cinsinden 4.5 kat küçüktür. İyonosfer ise, bir sonraki paragrafta verilen $f_1/f_2$ = 1.28 çarpanıyla, 3.5 kat küçülür.

İyonosferin (8.21)'deki çarpanı wide-lane için $+f_1/f_2$, narrow-lane için $-f_1/f_2$ olur; işaret dışında eşittirler. Bir sonraki kombinasyonun dayanağı budur.

### Melbourne-Wübbena kombinasyonu

*Fazların* wide-lane kombinasyonundan *kodların* narrow-lane kombinasyonunu çıkarın ([Melbourne, 1985][melbourne-1985]; [Wübbena, 1985][wubbena-1985]):

```math
L_{MW} = \frac{f_1L_1-f_2L_2}{f_1-f_2}-\frac{f_1P_1+f_2P_2}{f_1+f_2} .
\tag{8.26}
```

Geriye ne kalır? İki parçanın da geometri çarpanı 1'dir; uzaklık, saatler ve troposfer yok olur. İyonosferin çarpanı fazların wide-lane'inde $+f_1/f_2$ kadardır. Kodların narrow-lane'inde ise işaret fazlardakinin tersidir, yani çarpan $-(-f_1/f_2) = +f_1/f_2$ olur. İyonosfer de yok olur! Wind-up bile yok olur, çünkü $\phi_1$ ve $\phi_2$ içinde
aynı sayıda çevrimdir. Sonuç şudur:

```math
L_{MW} = \lambda_{WL}N_{WL}+\text{(iki fazın ve iki kodun bias'ları)}+\varepsilon .
\tag{8.27}
```

Böylece wide-lane ambiguity'sini tek bir uydunun ölçülerinden, konumu, saati ve atmosferi bilmeden elde ederiz. Gürültü kodlardan gelir: $\sigma_P\sqrt{f_1^2+f_2^2}/(f_1+f_2) = 0.71 \sigma_P$. $\sigma_P$ = 0.3 m ise bu, wide-lane çevriminin dörtte biridir. Birkaç dakikalık ortalama, gürültüyü tam sayıyı görmeye yetecek kadar küçültür.

### Kod eksi taşıyıcı (code minus carrier)

$P_j-L_j$ farkında da geometri yok olur:

```math
P_j-L_j = 2\mu_jI-\lambda_jN_j-\lambda_j\omega+\text{bias'lar}+\varepsilon_{P,j} .
\tag{8.28}
```

Faz gürültüsü ihmal edilebilir, dolayısıyla bu kombinasyon kodun gürültüsünü ve multipath'ini gösterir. İyonosfer iki kat girer, ama iki frekansın fazlarıyla giderilebilir. (8.23)'ten $I = (L_1-L_2)/(\mu_2-1)$ artı bir sabit bulunur. Herhangi bir $j$ frekansının kodu için şunu yazarız:

```math
MP_j = P_j-L_1-\frac{\mu_j+1}{\mu_2-1}\,(L_1-L_2) = \text{sabit}+\varepsilon_{P,j} .
\tag{8.29}
```

Kontrol için: $P_j-L_1$ farkı $\mu_jI+I$ içerir. Bir arkın ortalaması çıkarıldıktan sonra $MP_j$, epok epok kodun hatasıdır. Bir alıcının ve çevresinin kalitesini değerlendirmenin standart aracı budur ([Estey ve Meertens, 1999][estey-meertens-1999]).

### GRAPHIC

Tek frekansla da iyonosferden kurtulmak mümkündür, çünkü iyonosfer koda ve faza ters işaretle girer. İkisinin ortalaması ([Yunck, 1993][yunck-1993]) şöyledir:

```math
G = \frac{P_1+L_1}{2} = \rho+c\,(dt_r-dt^s)+T+\frac{\lambda_1N_1}{2}+\dots ,
\tag{8.30}
```

Bu ortalama iyonosferden bağımsızdır (*group and phase ionospheric calibration*). Gürültüsü kodunkinin yarısı kadardır ve bir ambiguity içerir. [16. bölüm](16-uncombined-ppp.md) bu kombinasyonu ele alır.

### Tablo

```python
def numbers(a, mu, sign):
    """Geometry, ionosphere and noise factors (8.18); sign -1 for phases, +1 for codes."""
    return sum(a), sign * sum(x * m for x, m in zip(a, mu)), np.sqrt(sum(x * x for x in a))

sigma_p, sigma_l = 0.30, 0.003                    # assumed noise of code and phase [m]
print("pair           combination     a1       a2   geometry  ionosphere  noise factor  wavelength [cm]  sigma: phase [mm]  code [m]")
for pair, fa, fb in (("L1/L2", f1, f2), ("L1/L5, E1/E5a", f1, f5)):
    mu, d = (1.0, (fa / fb) ** 2), fa**2 - fb**2
    for name, a, lam in (("first only", (1.0, 0.0), c / fa), ("iono-free", (fa**2 / d, -fb**2 / d), 2 * c * 10.23e6 / d if fb == f2 else c * 10.23e6 / d),
                         ("geom.-free", (1.0, -1.0), None), ("wide lane", (fa / (fa - fb), -fb / (fa - fb)), c / (fa - fb)),
                         ("narrow lane", (fa / (fa + fb), fb / (fa + fb)), c / (fa + fb))):
        g, q, s = numbers(a, mu, -1)
        wave = "" if lam is None else f"{100 * lam:.2f}"
        print(f"{pair:14s} {name:12s} {a[0]:7.3f} {a[1]:8.3f} {g + 0.0:8.2f} {q + 0.0:11.3f} {s:12.3f} {wave:>16s} {1000 * sigma_l * s:17.1f} {sigma_p * s:10.2f}")
    mw = np.hypot(sigma_p * np.hypot(fa, fb) / (fa + fb), sigma_l * np.hypot(fa, fb) / (fa - fb))
    print(f"{pair:14s} Melbourne-Wuebbena: sigma {mw:.3f} m = {mw / (c / (fa - fb)):.2f} wide-lane cycles")
```

```text
pair           combination     a1       a2   geometry  ionosphere  noise factor  wavelength [cm]  sigma: phase [mm]  code [m]
L1/L2          first only     1.000    0.000     1.00      -1.000        1.000            19.03               3.0       0.30
L1/L2          iono-free      2.546   -1.546     1.00       0.000        2.978             0.63               8.9       0.89
L1/L2          geom.-free     1.000   -1.000     0.00       0.647        1.414                                4.2       0.42
L1/L2          wide lane      4.529   -3.529     1.00       1.283        5.742            86.19              17.2       1.72
L1/L2          narrow lane    0.562    0.438     1.00      -1.283        0.713            10.70               2.1       0.21
L1/L2          Melbourne-Wuebbena: sigma 0.214 m = 0.25 wide-lane cycles
L1/L5, E1/E5a  first only     1.000    0.000     1.00      -1.000        1.000            19.03               3.0       0.30
L1/L5, E1/E5a  iono-free      2.261   -1.261     1.00       0.000        2.588             0.28               7.8       0.78
L1/L5, E1/E5a  geom.-free     1.000   -1.000     0.00       0.793        1.414                                4.2       0.42
L1/L5, E1/E5a  wide lane      3.949   -2.949     1.00       1.339        4.928            75.14              14.8       1.48
L1/L5, E1/E5a  narrow lane    0.572    0.428     1.00      -1.339        0.714            10.89               2.1       0.21
L1/L5, E1/E5a  Melbourne-Wuebbena: sigma 0.215 m = 0.29 wide-lane cycles
```

GPS L1/L5 ile Galileo E1/E5a'nın frekansları, dolayısıyla sayıları da aynıdır. Wide-lane ve narrow-lane satırlarını okuyun: iyonosfer çarpanlarının büyüklükleri aynı, işaretleri terstir. İki fazın hiçbir kombinasyonu bütün üstünlükleri bir arada taşımaz. Düşük gürültü, iyonosferden bağımsızlık ve uzun dalga boyu birbirini dışlar. Üçüncü bir frekans yeni olanaklar getirir; örneğin Galileo'nun E5a ve E5b frekansları arasında dalga boyu 9.77 m olan bir wide-lane kurulabilir.

### Gerçek veriyle kombinasyonlar

Aşağıda GPS uydusu G07'nin Zimmerwald'daki üç saati görülüyor; hesap (8.23), (8.26) ve (8.29) ile yapıldı:

![G07 uydusunun Melbourne-Wübbena, geometry-free ve multipath kombinasyonları](figures/ch08-combinations.svg)

*Gerçek ölçüler (ZIMM istasyonu, 9 Nisan 2024, G07 uydusu). Üstte: wide-lane çevrimi cinsinden Melbourne-Wübbena kombinasyonu. Bir sabitin çevresinde saçılıyor. Ortada: kodun (gri) ve fazın (mavi, düzeye oturtulmuş) geometry-free kombinasyonları. İyonosferin değişimini gösteriyorlar; faz yüz kat daha hassas. Altta: $MP_1$ kombinasyonu,
yani L1'deki kodun gürültüsü ve multipath'i. Son saatte uydu 30° yükseklik açısından 8° yükseklik açısına alçalıyor ve kodun saçılması artıyor.*

## 8.7 Ionosphere-free kombinasyonun ambiguity'si

### Neden tam sayı değildir?

$L_{IF}$ içindeki ambiguity terimi şudur:

```math
B = \alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2 = \frac{c\,(f_1N_1-f_2N_2)}{f_1^2-f_2^2} .
\tag{8.31}
```

$N_1$ ve $N_2$ tam sayıdır, ama önlerindeki çarpanların oranı basit değildir. L1 ve L2 için $f_1 = 154f_0$ ve $f_2 = 120f_0$ olduğundan ortak çarpan dışarı alınabilir: $f_1N_1-f_2N_2 = 2f_0 (77N_1-60N_2)$. Demek ki $B$, $2cf_0/(f_1^2-f_2^2)$ değerinin tam sayı katıdır. Fakat bu "dalga boyu" yalnızca 6.3 mm'dir, yani aşağı yukarı $L_{IF}$'nin gürültüsü kadardır. Doğru tam sayıyı bu
yoldan hiçbir yöntem bulamaz.

### İki tam sayıya ayırma

Çıkış yolu iki adımda ilerlemektir: önce wide-lane, sonra narrow-lane. $N_2 = N_1-N_{WL}$ eşitliğini (8.31)'e koyun:

```math
f_1N_1-f_2N_2 = (f_1-f_2)N_1+f_2N_{WL} .
```

$f_1^2-f_2^2 = (f_1-f_2)(f_1+f_2)$ ile şunu elde ederiz:

```math
B = \underbrace{\frac{c}{f_1+f_2}}_{\lambda_{NL}}N_1+\underbrace{\frac{c\,f_2}{f_1^2-f_2^2}}_{\beta_{WL}}N_{WL} .
\tag{8.32}
```

Bu küçük formül, PPP'de ambiguity çözümünün temelidir ([Ge vd., 2008][ge-2008]). Wide-lane tam sayısı Melbourne-Wübbena kombinasyonundan gelir; bunun için birkaç desimetrelik hassasiyet yeter. O bilinince $B$'nin geri kalanı, 10.7 cm olan **narrow-lane dalga boyunun** tam sayı katıdır. Bu dalga boyu faz gürültüsünden çok daha büyüktür, dolayısıyla $N_1$
bulunabilir. Ayrıntıları, özellikle de bias'lara ne olduğunu 19. bölüm açıklar.

```python
rng = np.random.default_rng(8)
lam1, lam2, lam_nl, lam_wl = c / f1, c / f2, c / (f1 + f2), c / (f1 - f2)
beta_wl = c * f2 / (f1**2 - f2**2)
n1, n2 = rng.integers(-10**7, 10**7, (2, 1000))
direct = alpha1 * lam1 * n1 + alpha2 * lam2 * n2
split = lam_nl * n1 + beta_wl * (n1 - n2)
print(f"narrow lane {lam_nl * 100:.2f} cm, factor of the wide lane {beta_wl * 100:.2f} cm, wide lane {lam_wl * 100:.2f} cm")
print(f"largest difference between (8.31) and (8.32): {np.abs(direct - split).max() * 1000:.6f} mm")
print(f"effective wavelength of the ionosphere-free combination: {2 * c * 10.23e6 / (f1**2 - f2**2) * 1000:.2f} mm")
```

```text
narrow lane 10.70 cm, factor of the wide lane 37.75 cm, wide lane 86.19 cm
largest difference between (8.31) and (8.32): 0.000002 mm
effective wavelength of the ionosphere-free combination: 6.29 mm
```

### Gerçek veride tam sayılar

Wide-lane tam sayılarını *görebilir* miyiz? ZIMM'in 100 dakikadan uzun süre gözlediği GPS uyduları için Melbourne-Wübbena kombinasyonunun ortalamasını hesaplıyoruz. (8.27)'ye göre geriye bias'lar kalır. Uydularınki bias dosyasından bilinir. Alıcınınki bütün uydular için aynıdır. Demek ki düzeltmeden sonra
değerler, tam sayı artı ortak bir kesir olmalıdır.

Dikkat edilecek bir ayrıntı var. İki frekansta farklı olan bir terim (8.26)'da yok olmaz. Bazı uyduların (GPS Block III) antenlerinde L1 ve L2'nin elektriksel merkezleri birbirinden yarım metre uzaktadır. Kodda ve fazda eşit olmak üzere L1'deki $d_1$ ve L2'deki $d_2$ uzaklık hatası, kombinasyonu şu kadar değiştirir:

```math
\delta L_{MW} = \frac{f_1d_1-f_2d_2}{f_1-f_2}-\frac{f_1d_1+f_2d_2}{f_1+f_2} = \frac{2f_1f_2}{f_1^2-f_2^2}\,(d_1-d_2) ,
\tag{8.33}
```

Bu, farkın dört katıdır. Örnek program düzeltmeyi bir anten dosyasındaki ofsetlerle hesaplar:

```python
obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz")
antex = io.read_antex("tests/data/igs20_2309_satellites_sample.atx.gz")

def melbourne_wuebbena(L1, L2, P1, P2):
    """Wide-lane cycles from phases and codes in metres."""
    return ((f1 * L1 - f2 * L2) / (f1 - f2) - (f1 * P1 + f2 * P2) / (f1 + f2)) / lam_wl

print("                            mean of the combination [cycles]            fraction")
print("satellite  epochs  scatter  observed   - biases   - antenna   observed  - biases  - antenna")
last = []
for name in map(str, obs.systems["G"].sats):
    P1, P2, L1, L2 = (obs.series(name, k) for k in ("C1C", "C2W", "L1C", "L2W"))
    mw = melbourne_wuebbena(L1 * lam1, L2 * lam2, P1, P2)
    epochs, scatter = np.isfinite(mw).sum(), np.nanstd(mw)
    if epochs < 200 or scatter > 1:               # long arcs without cycle slips only
        continue
    osb = [bias.phase_osb(name, "L1C", day), bias.phase_osb(name, "L2W", day), bias.code_osb(name, "C1C", day), bias.code_osb(name, "C2W", day)]
    d = [-antex.satellite(name, day).pco(k)[2] * np.cos(np.radians(10)) for k in ("G01", "G02")]     # towards the Earth, mean nadir angle 10 deg
    m0 = np.nanmean(mw)
    m1 = m0 - melbourne_wuebbena(*osb)
    m2 = m1 - melbourne_wuebbena(d[0], d[1], d[0], d[1])
    last.append(m2 % 1)
    print(f"{name:8s} {epochs:6d} {scatter:9.2f} {m0:11.3f} {m1:10.3f} {m2:10.3f} {m0 % 1:11.2f} {m1 % 1:9.2f} {m2 % 1:10.2f}")
print(f"mean fraction {np.mean(last):.2f}, standard deviation {np.std(last):.2f} cycles")
```

```text
                            mean of the combination [cycles]            fraction
satellite  epochs  scatter  observed   - biases   - antenna   observed  - biases  - antenna
G05         360      0.14     -27.114    -29.196    -29.196        0.89      0.80       0.80
G07         360      0.19     -40.894    -43.162    -43.162        0.11      0.84       0.84
G09         218      0.27     -47.149    -44.135    -44.135        0.85      0.87       0.87
G13         360      0.18     -33.864    -36.112    -36.112        0.14      0.89       0.89
G14         345      0.22     -30.779    -33.429    -31.224        0.22      0.57       0.78
G15         233      0.25     -42.113    -44.193    -44.193        0.89      0.81       0.81
G20         360      0.14     -27.571    -28.137    -28.137        0.43      0.86       0.86
G22         263      0.25     -39.252    -41.138    -41.138        0.75      0.86       0.86
G30         360      0.11     -79.773    -75.037    -75.037        0.23      0.96       0.96
mean fraction 0.85, standard deviation 0.05 cycles
```

Son üç sütuna bakın. Ham ortalamaların kesirleri 0 ile 1 arasında dağınıktır. Uydu bias'ları düzeltilince biri dışında bütün uydular ortak bir kesirde birleşir. İstisna, bir Block III uydusu olan G14'tür. Antenlerinin ofseti kombinasyonu iki çevrimden fazla değiştirir; bu da düzeltilince uydu ötekilere katılır.
Geriye kalan 0.85'lik ortak kesir, alıcının bias'ıdır. Onu çıkarın, karşınızda 0.05 çevrimlik bir saçılmayla tam sayılar durur. Ambiguity'lerin tam sayı oluşu kuramsal bir düşünce değildir. Verinin içindedir.

## 8.8 Denklem iş başında: bir epokun bütçesi

Artık sayıları yerine koymanın zamanı geldi. Zimmerwald istasyonunun koordinatları birkaç milimetre doğrulukla biliniyor. O halde bu istasyonun ölçüleri için (8.5)'in her terimini hesaplayabiliriz. Geriye, bütün uydular için aynı olan alıcı saati ile gürültü kalmalıdır. Bir terim eksik olsaydı ya da yanlış işaretle girseydi bunu görürdük. (Birlikte bir iki desimetre eden gelgitler ile alıcı anteni burada hesaba katılmadı.)

```python
from pygnsslab.coords import azimuth_elevation, ecef_to_geodetic
from pygnsslab.models.satellite import nominal_attitude, sagnac_rotate, shapiro_delay
from pygnsslab.models.troposphere import niell_mapping, zenith_delays
from pygnsslab.orbits.precise import PreciseEphemeris
from pygnsslab.orbits.sunmoon import sun_moon_ecef

orbit = PreciseEphemeris(io.read_sp3("tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz"), io.read_rinex_clk("tests/data/COD0OPSFIN_20241000000_CLK_sample.CLK.gz"))
station = np.array([4331296.7974, 567556.2244, 4633134.1571])                                # known position

k = int(np.nonzero(obs.epochs == day)[0][0])
P1 = obs.grid("G", "C1C")[k]
names = [str(s) for s, v in zip(obs.systems["G"].sats, P1) if np.isfinite(v)]
P1 = P1[np.isfinite(P1)]
clock = orbit.state(names, day, -P1 / c)[1]
sat, clock = orbit.state(names, day, -P1 / c - clock)                                       # emission time (7.36)
sat = sagnac_rotate(sat, np.linalg.norm(sat - station, axis=1) / c)                          # (7.38)
rho = np.linalg.norm(sat - station, axis=1)
u = (sat - station) / rho[:, None]
az, el = azimuth_elevation(station, sat)
lat, lon, height = map(float, ecef_to_geodetic(station))
dry, wet = zenith_delays(lat, height)
map_dry, map_wet = niell_mapping(el, lat, height, 100.0)
T = dry * map_dry + wet * map_wet                                                            # troposphere, chapter 9
osb = np.array([[bias.code_osb(s, x, day) for x in ("C1C", "C2W")] for s in names])
mu2 = (f1 / f2) ** 2
I = np.empty(len(names))
for i, s in enumerate(names):                                                                # ionosphere, levelled (8.24)
    p_gf = (obs.series(s, "C2W") - osb[i, 1]) - (obs.series(s, "C1C") - osb[i, 0])
    l_gf = obs.series(s, "L1C") * lam1 - obs.series(s, "L2W") * lam2
    I[i] = (l_gf[k] + np.nanmean(p_gf - l_gf)) / (mu2 - 1)
body = nominal_attitude(sat, sun_moon_ecef(day)[0])                                          # axes of the satellites, chapter 11
antenna = np.array([u[i] @ sum(antex.satellite(s, day).pco("G01")[j] * body[j][i] for j in range(3)) for i, s in enumerate(names)])
rest = P1 - (rho - c * clock + T + I + shapiro_delay(station, sat) + antenna + osb[:, 0])

print("sat elev.      P1 [m]        rho [m]   -c dts [m]     T      I    ant.   bias   rest [m]")
for i in np.argsort(-el):
    print(f"{names[i]} {np.degrees(el[i]):4.0f} {P1[i]:14.2f} {rho[i]:14.2f} {-c * clock[i]:12.2f} {T[i]:6.2f} {I[i]:6.2f} {antenna[i]:6.2f} {osb[i, 0]:6.2f} {rest[i]:8.2f}")
print(f"receiver clock (median of the rest): {np.median(rest):.2f} m = {np.median(rest) / c * 1e9:.1f} ns, scatter {np.std(rest):.2f} m")

world = io.read_ionex("tests/data/COD0OPSFIN_20241000000_GIM_sample.INX.gz")                    # map of the ionosphere, chapter 10
b1_minus_b2 = world.receiver_bias["G", "ZIMM"] * 1e-9 * c                                      # of this receiver, from the same file
print(f"column I minus the delay from the map: {np.mean(I - world.slant_delay(day, lat, lon, az, el, f1)):.2f} m, receiver bias (b2 - b1) / (mu2 - 1): {-b1_minus_b2 / (mu2 - 1):.2f} m")
```

```text
sat elev.      P1 [m]        rho [m]   -c dts [m]     T      I    ant.   bias   rest [m]
G30   83    20523946.34    20401631.03    122311.95   2.13   7.63  -1.47   3.13    -8.08
G20   66    20462834.30    20577020.35   -114186.70   2.31   7.58  -1.26  -0.16    -7.84
G07   55    21578375.29    21547480.79     30894.67   2.59   7.69  -0.75  -1.59    -8.13
G05   50    21301580.46    21251079.77     50500.53   2.77   7.64  -0.73  -1.73    -7.80
G13   36    21930936.88    22123151.52   -192215.39   3.61   8.13  -1.26  -1.74    -8.01
G14   26    23142020.62    23253403.42   -111386.54   4.82   9.90  -1.16  -1.57    -8.26
G09   22    23396784.39    23442838.98    -46062.27   5.59   9.23  -1.37   2.06    -7.84
G11   19    23958145.59    23768942.13    189197.65   6.49   9.59  -1.16  -1.86    -7.25
G22   10    24373360.66    24374344.67      -997.25  11.55  10.98  -0.91  -1.26    -7.13
receiver clock (median of the rest): -7.84 m = -26.2 ns, scatter 0.36 m
column I minus the delay from the map: 4.98 m, receiver bias (b2 - b1) / (mu2 - 1): 5.17 m
```

Bir satırı soldan sağa izleyin. Pseudorange ile uzaklık arasında yüzlerce kilometreye varan fark vardır, çünkü uydu saatleri o kadar yanlıştır. Bilinen bütün terimler çıkarılınca 20 000 km'lik sayılardan geriye yaklaşık $-7.8$ m kalır ve bu değer birkaç desimetre içinde bütün uydularda aynıdır. Ortak değer (alıcının bias'ı ile birlikte) alıcı saatidir, saçılma ise kodun gürültüsü ve
multipath'idir. Gözlem denklemi doğrudur.

Sütunlardan biri ikinci bir bakışı hak ediyor. Gece saat birde zenitte 7.6 m'lik bir iyonosfer gecikmesi çok fazladır. Dünya iyonosfer haritası yalnızca 2 m kadar veriyor. Yaklaşık 5 m olan fark bütün uydularda hemen hemen aynıdır; nereden geldiğini son satır gösteriyor. Geometry-free kombinasyon (8.23) kod
bias'larının farkını, $b_2-b_1$ terimini içerir. Uydularınkini düzelttik, ama alıcınınkini düzeltmedik. Bu fark $\mu_2-1$ ile bölününce fazladan iyonosfer gibi görünür. Konum için zararsızdır: bütün uydularda ortaktır ve geriye kalan kısma, yani alıcı saatine karışır. Ama iyonosferin kendisini isteyen biri
bu bias'ı bilmek zorundadır ([23. bölüm](23-atmosphere-sounding.md)). Bu tür karışımların istisna değil kural olduğunu 8.11 kısmında göreceğiz.

Uygulamada konum bilinmez ve işlemi tersine çeviririz: geriye kalanı olabildiğince küçük yapan konumu ve saati ararız. [13. bölümün](13-single-point-positioning.md) en küçük kareler dengelemesi budur.

## 8.9 Farklar

Bir terimi modellemek yerine yok olmasını sağlayabiliriz. Bağıl konumlamanın düşüncesi budur ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 26. bölüm). $a$ ve $b$ adlı iki alıcı aynı uyduları aynı anda gözler.

![İki alıcı ve iki uydu arasında tekli ve ikili farklar](figures/ch08-differences.svg)

*İki alıcı, iki uydu, dört ölçü. Alıcılar arasındaki tekli fark uyduya ait her şeyi yok eder. İkili fark alıcılara ait olanı da yok eder.*

Alıcılar arasındaki **tekli fark** (single difference) aynı uydu için alınır: $\Delta L^s = L_b^s-L_a^s$. Uydu saati ve uydu bias'ları iki ölçüde aynıdır ve yok olur:

```math
\Delta L^s_j = \Delta\rho^s+c\,\Delta dt_r+\Delta T^s-\mu_j\Delta I^s+\lambda_j\Delta N^s_j+\Delta\beta_{r,j}+\varepsilon .
\tag{8.34}
```

Alıcılar birbirine yakınsa sinyaller hemen hemen aynı atmosferden geçer; $\Delta T$ ve $\Delta I$ da küçük kalır. Yörünge hatalarının yalnız (baz uzunluğu)/(uydunun uzaklığı) kadarlık kesri kalır: 1 m'lik yörünge hatası, 10 km'lik bazda 0.5 mm olur. **Uydu saatlerinin bilinmesine hiç gerek yoktur.** (Yalnızca uydunun gönderilme anındaki
konumu için saat hatasını bir mikrosaniye doğrulukla bilmek gerekir.)

**İkili fark** (double difference), farklı uydulara ait iki tekli farkın farkıdır: $\nabla\Delta L^{sk} = \Delta L^s-\Delta L^k$. Bu kez alıcı saatleri ve alıcı bias'ları da yok olur:

```math
\nabla\Delta L^{sk}_j = \nabla\Delta\rho^{sk}+\nabla\Delta T^{sk}-\mu_j\nabla\Delta I^{sk}+\lambda_j\nabla\Delta N^{sk}_j+\varepsilon .
\tag{8.35}
```

Geriye geometri, atmosferin küçük kalıntıları ve ambiguity kalır. Bütün bias'lar yok olduğu için ikili fark ambiguity'si gerçek bir **tam sayıdır**. Ambiguity çözümünün ilk olarak ikili farklarla başarılması bundandır ([18. bölüm](18-baselines.md)).

**Üçlü fark** (triple difference), ikili farkların iki epok arasındaki farkıdır. Sabit olan ambiguity yok olur. Geriye geometrinin değişimi kalır. Üçlü farkta ambiguity yoktur; kaba çözümler ve cycle slip'leri bulmak için elverişlidir, ama bilginin büyük kısmını atar.

| yok olan terim | tekli fark (alıcılar arası) | ikili fark | üçlü fark |
|---|---|---|---|
| uydu saati, uydu bias'ları | evet | evet | evet |
| alıcı saati, alıcı bias'ları | hayır | evet | evet |
| yörünge, atmosfer | kısa bazlarda küçülür | küçülür | daha da küçülür |
| ambiguity | hayır | hayır, ama tam sayıdır | evet |
| tek ölçünün gürültüsü $\sigma$ iken farkınki | $1.4\sigma$ | $2\sigma$ | $2.8\sigma$ |

### Tek antene bağlı iki alıcıyla bir sınama

Wettzell'de farklı üreticilerin iki alıcısı *aynı* antene bağlıdır. Bazın uzunluğu sıfırdır. Geometri, atmosfer, hatta multipath ikisinde de aynıdır ve yok olur. (8.35)'e göre fazın ikili farkı bir tam sayı artı alıcıların gürültüsü olmalıdır. Bakalım:

```python
a = io.read_rinex_obs("tests/data/WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz")
b = io.read_rinex_obs("tests/data/WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz")
common = [s for s in map(str, a.systems["G"].sats) if s in set(map(str, b.systems["G"].sats))]
single = {k: np.array([b.series(s, k) - a.series(s, k) for s in common]) for k in ("C1C", "L1C", "C2W", "L2W")}
full = np.all([np.isfinite(v).all(axis=1) for v in single.values()], axis=0)
common = [s for s, ok in zip(common, full) if ok]
print("120 epochs, reference satellite", common[0])
print("            first epoch:  code L1 [m]   phase L1 [cycles]   phase L2 [cycles]   scatter: code L1 [m]   phase L1 [mm]")
for i in range(1, len(common)):
    dd = {k: (v[full][i] - v[full][0]) for k, v in single.items()}
    print(f"{common[i]} - {common[0]} {dd['C1C'][0]:22.2f} {dd['L1C'][0]:19.3f} {dd['L2W'][0]:19.3f} {np.std(dd['C1C']):22.2f} {1000 * lam1 * np.std(dd['L1C']):15.1f}")
print("single difference", common[0], "of the first epochs:", single["L1C"][full][0][:3].round(2), "cycles")
```

```text
120 epochs, reference satellite G03
            first epoch:  code L1 [m]   phase L1 [cycles]   phase L2 [cycles]   scatter: code L1 [m]   phase L1 [mm]
G04 - G03                   0.09             -15.992              -4.001                   0.24             1.4
G06 - G03                   0.36               9.002              -1.004                   0.33             1.7
G09 - G03                  -0.00              18.010               3.001                   0.29             1.3
G17 - G03                  -1.13               8.014              12.991                   0.39             2.2
G19 - G03                  -0.34               6.018              14.000                   0.31             1.7
G31 - G03                   0.35              14.021               4.001                   0.38             2.0
single difference G03 of the first epochs: [-839.45 -839.43 -839.43] cycles
```

![Sıfır bazın ikili farkları](figures/ch08-zero-baseline.svg)

*Aynı antene bağlı iki alıcının ikili farkları, bütün uydular, 120 epok. Solda: L1'deki kod. Sağda: tam sayılar çıkarıldıktan sonra L1'deki faz, milimetre cinsinden. Ölçekler arasında 100 kat fark vardır.*

Fazların ikili farkları, bir çevrimin yüzde biri dolayında bir sapmayla tam sayıdır: $-16$, 9, 18 ve böyle devam eder. Tekli farklar ise tam sayı değildir ve alıcı saatleriyle birlikte değişir. Saçılma, alıcıların saf gürültüsünü gösterir. Dört ölçü işe karıştığı için 2'ye bölünce fazda 0.7 ile 1.1 mm, kodda 0.12 ile 0.2 m arası bulunur. 6.7 kısmında
sinyal gücünden öngördüğümüz büyüklük mertebesi budur.

### Farklar korelasyonludur

Referans uydusu aynı olan iki ikili fark, referans uyduya ait aynı ölçüleri içerir. Bu ölçülerdeki bir hata ikisinde de ortaya çıkar. Bu yüzden ikili farklar birbirinden bağımsız değildir ve dengeleme bunu bilmelidir.

$2n$ ölçü birbirinden bağımsız, varyansları da $\sigma^2$ olsun. $n$ tekli fark, yani $\Delta\mathbf y$, farklı ölçülerden oluşur; dolayısıyla bunlar da bağımsızdır ve varyansları $2\sigma^2$ olur: $\mathbf R_\Delta = 2\sigma^2\mathbf I$. İkili farklar $\nabla\Delta\mathbf y = \mathbf D \Delta\mathbf y$ biçimindedir; referans uydu 1 numaralı uyduysa bu dönüşümün matrisi şöyledir:

```math
\mathbf D = \begin{pmatrix}-1&1&0&\cdots&0\\-1&0&1&\cdots&0\\ \vdots&&&\ddots&\\-1&0&0&\cdots&1\end{pmatrix} .
```

Kovaryansların yayılması ([4. bölüm](04-least-squares.md)) şunu verir:

```math
\mathbf R_{\nabla\Delta} = \mathbf D\mathbf R_\Delta\mathbf D^\top = 2\sigma^2\mathbf D\mathbf D^\top
= 2\sigma^2\begin{pmatrix}2&1&\cdots&1\\1&2&\cdots&1\\ \vdots&&\ddots&\\1&1&\cdots&2\end{pmatrix} .
\tag{8.36}
```

Köşegende bir satırın kendisiyle çarpımı vardır: $1+1 = 2$. Farklı iki satırın ortak yanı yalnızca referans uydunun $-1$ değeridir; çarpımları 1 eder. Demek ki varyans $4\sigma^2$, herhangi iki ikili fark arasındaki korelasyon katsayısı da $0.5$ olur.

Ağırlıklar bu matristen kurulursa hangi uydunun referans seçildiğinin önemi kalmaz. Özgün ölçülerle yapılan ve her epokta her uydu ve her alıcı için bir saat hatası kestiren dengeleme de tamamen aynı sonucu verir (alıştırma 8.7). Fark almak saatleri yok etmenin bir yoludur, yeni bir bilgi kaynağı değildir. Korelasyonlar
göz ardı edilirse sonuç referans uyduya bağlı olur ve olabileceğinden daha az hassas çıkar.

## 8.10 Doğrusallaştırma: tasarım matrisi

Ölçüler konuma uzaklık üzerinden bağlıdır ve bu bağıntı doğrusal değildir. Dengeleme (4. bölüm) için türevlere ihtiyacımız var. $\rho^2 = (\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)$ eşitliğinden, küçük bir $d\mathbf r_r$ değişimi için şu çıkar:

```math
2\rho\,d\rho = -2\,(\mathbf r^s-\mathbf r_r)\cdot d\mathbf r_r \quad\Rightarrow\quad
\frac{\partial\rho}{\partial\mathbf r_r} = -\frac{(\mathbf r^s-\mathbf r_r)^\top}{\rho} = -\mathbf u^\top .
\tag{8.37}
```

**Uzaklığın türevi, uyduya yönelen birim vektörün eksi işaretlisidir.** Bu akla yatkındır: uyduya doğru atılan bir metrelik adım uzaklığı bir metre kısaltır. Yana atılan adım ise uzaklığı değiştirmez.

Doğrusal yaklaşım ne kadar iyidir? Serinin bir sonraki terimi $\lvert\delta_\perp\rvert^2/(2\rho)$ olur; $\delta_\perp$ adımın bakış doğrultusuna dik bileşenidir. 100 m'lik bir adım ve $\rho$ = 22 000 km için bu terim 0.2 mm'dir. 10 km'lik adımda 2.3 m olur; o zaman iterasyon yapılır.

Bir uydunun $j$ frekansındaki kombine edilmemiş ölçülerini alalım. Bilinmeyenler konum, alıcı saati (metre cinsinden), troposferin zenitteki ıslak gecikmesi ($m_w$ mapping fonksiyonuyla, 9. bölüm), eğik iyonosfer gecikmesi ve ambiguity (metre cinsinden) olsun. Tasarım matrisinin satırları şöyledir:

```math
\begin{array}{l|ccccc}
 & \delta\mathbf r_r & c\,dt_r & ZWD & I^s & A^s_j \\ \hline
P^s_j & -\mathbf u^\top & 1 & m_w(E) & +\mu_j & 0 \\
L^s_j & -\mathbf u^\top & 1 & m_w(E) & -\mu_j & 1
\end{array}
\tag{8.38}
```

Ionosphere-free kombinasyonda $I^s$ sütunu ortadan kalkar. Başka uydu sistemleri için, sistemler arası bias'ı taşıyan bir sütun eklenir. İki satırı küçük adımlarla kontrol ediyoruz:

```python
def distance(r):
    return np.linalg.norm(sat[0] - r)

step = 1.0
numerical = [(distance(station + step * e) - distance(station - step * e)) / (2 * step) for e in np.eye(3)]
print("derivative of the distance:", np.round(numerical, 6), "   -u:", np.round(-u[0], 6))
for size in (100.0, 10000.0):
    side = np.cross(u[0], [0, 0, 1.0]); side *= size / np.linalg.norm(side)
    print(f"step of {size:6.0f} m to the side: distance changes by {1000 * (distance(station + side) - distance(station)):9.2f} mm, formula {1000 * size**2 / 2 / rho[0]:9.2f} mm")
```

```text
derivative of the distance: [-0.352646  0.51463  -0.781534]    -u: [-0.352646  0.51463  -0.781534]
step of    100 m to the side: distance changes by      0.24 mm, formula      0.24 mm
step of  10000 m to the side: distance changes by   2352.82 mm, formula   2352.82 mm
```

## 8.11 Ne kestirilebilir, ne kestirilemez?

Şimdi sayalım. Bir alıcı $n$ uyduyu iki frekansta, kod ve faz olarak gözlüyor. Konumun, uydu saatlerinin ve troposferin bilindiğini varsayalım. O zaman bilinmeyenler alıcı saati, alıcının iki kod bias'ı ve iki faz bias'ı, ayrıca her uydu için iyonosfer gecikmesi ile iki ambiguity'dir. Yeterince ölçüyle bunların hepsini
kestirebilir miyiz?

Hayır, ne kadar uzun ölçersek ölçelim. Bilinmeyenlerde öyle değişiklikler vardır ki ölçülerin hiçbirine dokunmaz:

1. **Saat ve bias'lar.** $c dt_r$ değerine $x$ ekleyin, dört bias'ın hepsinden $x$ çıkarın.
2. **İyonosfer ve bias'lar.** Bütün uyduların iyonosfer gecikmelerine $y$ ekleyin ve bias'ları düzeltin: $b_1-y$, $b_2-\mu_2y$, $\beta_1+y$, $\beta_2+\mu_2y$.
3. **Ambiguity'ler ve faz bias'ları.** 1 numaralı frekansın bütün ambiguity'lerine (metre cinsinden) $z$ ekleyin, aynı değeri $\beta_1$'den çıkarın.
4. Aynısı 2 numaralı frekans için.

Matris diliyle söylersek, tasarım matrisinin sütunları doğrusal bağımlıdır: matrisin **rank eksikliği** (rank defect) 4'tür (4. bölüm). Normal denklem matrisi tekildir. Bu sayısal bir sorun değil, bir mantık sorunudur: soru yanlış sorulmuştur.

Çözüm, yalnız bilinebilecek olanı sormaktır. Bilinmeyenleri **kestirilebilir** (estimable) bilinmeyenler halinde birleştiririz. Hangi birleşimi seçeceğiz? Kural olarak kod bias'larının ionosphere-free kombinasyonunu saatin üstlenmesini isteriz, çünkü uydu saatleri böyle tanımlanmıştır. Kod denklemlerini şu büyüklüklerle yeniden yazalım:

```math
c\,d\tilde t_r = c\,dt_r+\alpha_1b_1+\alpha_2b_2, \qquad \tilde I = I+\frac{b_2-b_1}{\mu_2-1} .
\tag{8.39}
```

$P_1 = \rho+c d\tilde t_r+\tilde I$ ve $P_2 = \rho+c d\tilde t_r+\mu_2\tilde I$ eşitliklerinin tam olarak sağlandığını kontrol edebilirsiniz: bias'lar denklemlerden kaybolmuş, yeni bilinmeyenlerin içine gizlenmiştir. (İki denklemin ionosphere-free kombinasyonu birinci bilinmeyeni, geometry-free kombinasyonu ikincisini verir.) O zaman $L_j = \rho+c d\tilde t_r-\mu_j\tilde I+A_j$ faz denklemi şunu gerektirir:

```math
A_j = \lambda_jN_j+\beta_j-(\alpha_1b_1+\alpha_2b_2)+\mu_j\,\frac{b_2-b_1}{\mu_2-1} .
\tag{8.40}
```

Bir programın *ambiguity* diye kestirdiği şey budur: tam sayı çarpı dalga boyu, **artı faz bias'ı, artı kod bias'larının birleşimleri**. Bu bir gerçel sayıdır, dalga boyunun katı değildir. Tek bir alıcının ambiguity'lerinin neden başta tam sayı olmadığını ve bunu değiştirmek için ne gerektiğini şimdi anlıyoruz: uyduların bias'ları bilinmeli (saatlerle tutarlı
bias dosyalarından), alıcının bias'ları ise yok olmalıdır (iki uydu arasındaki farkla). Kestirilebilir parametrelerin seçiminin ardındaki matematiksel kurama S-sistemi kuramı (S-system theory) denir; [Odijk vd. (2016)][odijk-2016] bunu bu denklemlerin bütün biçimlerine uygular.

Başka bir uydu sisteminin sinyalleri alıcıda başka yollardan geçer ve (8.39)'daki bias birleşimi onlar için farklıdır. İkinci bir uydu sisteminin kendi saatine ya da, aynı anlama gelmek üzere, bir **sistemler arası bias'a** (inter-system bias) ihtiyaç duyması bundandır ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 21. bölüm).

Rank hesaplanabilir:

```python
n = 6
def design(estimable):
    rows = []
    for epoch in range(3):                        # clock and ionosphere new at each epoch, biases and ambiguities constant
        for s in range(n):
            for j, m in enumerate((1.0, mu2)):
                for phase in (0, 1):
                    clk, ion, amb = np.zeros(3), np.zeros(3 * n), np.zeros(2 * n)
                    clk[epoch], ion[3 * s + epoch], amb[2 * s + j] = 1, (-m if phase else m), phase
                    bias_cols = np.zeros(4)
                    bias_cols[2 * phase + j] = 1
                    rows.append(np.concatenate([clk, ion, amb] + ([] if estimable else [bias_cols])))
    return np.array(rows)

for estimable in (False, True):
    A = design(estimable)
    print(f"{'estimable unknowns' if estimable else 'all unknowns      '}: {A.shape[0]} observations, {A.shape[1]} unknowns, rank {np.linalg.matrix_rank(A)}, defect {A.shape[1] - np.linalg.matrix_rank(A)}")
```

```text
all unknowns      : 72 observations, 37 unknowns, rank 33, defect 4
estimable unknowns: 72 observations, 33 unknowns, rank 33, defect 0
```

Eksiklik, saydığımız 4'tür. Alıcının dört bias'ı öteki bilinmeyenlerin içine alındıktan sonra matris tam ranklıdır.

Genel dersi aklınızda tutun. İki bilinmeyen bütün ölçülerde yalnız bir toplam veya bir fark olarak görünüyorsa birbirinden ayrılamaz: saat ile kod bias'ı, iyonosfer ile diferansiyel kod bias'ı, ambiguity ile faz bias'ı böyledir. Ya biri bilinmelidir ya da ikisi tek bilinmeyen olarak kestirilir. Bir program "alıcı saati" veya "ambiguity" verdiğinde, içinde başka ne olduğunu sorun.

## 8.12 Sık yapılan hatalar

* **Yanlış işaret.** Uydu saati eksi işaretle girer, iyonosfer koda ve faza ters işaretlerle girer, OSB çıkarılır. 8.8 kısmındaki gibi bilinen koordinatlarla yapılan bir sınama bu tür hataları hemen bulur.
* **$T_{GD}$'yi veya tek bir OSB'yi, saatin sinyallerinden kurulan ionosphere-free kombinasyona uygulamak.** Düzeltme ya kombinasyondan önce her frekansa uygulanmalı ya da hiç uygulanmamalıdır. İlk durumda kombinasyonda kendiliğinden yok olur.
* **Bias'ı ve saati farklı kaynaklardan almak.** OSB'ler aynı ürünün saatlerine dayanır.
* **Bias'ları farklı olan ölçüleri birleştirmek.** `C1C` ve `C2W` ile kurulan bir kombinasyon `C1C`'nin bias'ını gerektirir.
* **"Ionosphere-free kombinasyon her zaman daha iyidir."** Gürültüyü üç katına çıkarır. İyonosferin farklarda yok olduğu kısa bazlarda tek tek frekanslar daha iyidir.
* **İkili farkların korelasyonlarını ihmal etmek.** Bkz. (8.36).
* **"Float ambiguity bir tam sayıya yakın olmalıdır."** Bias düzeltmeleri yapılmadıkça herhangi bir sayı olabilir (8.40).

## Özet

* Kod: $P_j = \rho+c(dt_r-dt^s)+T+\mu_jI+b_{r,j}+b^s_j+\varepsilon$.
* Faz: $L_j = \rho+c(dt_r-dt^s)+T-\mu_jI+\lambda_jN_j+\lambda_j\omega+\beta_{r,j}+\beta^s_j+\varepsilon$.
* Doppler: $-\lambda_jD_j = \mathbf u\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r)+c(\dot{dt}_r-\dot{dt}^s)+\dots$
* Yayımlanan uydu saatleri kod bias'larının ionosphere-free kombinasyonunu içerir. OSB ölçüden çıkarılır; $\text{OSB}_1 = \alpha_2\text{DSB}_{12} = cT_{GD}$.
* Bir kombinasyonun geometri, iyonosfer ve gürültü için birer çarpanı ve bir ambiguity'si vardır.

| kombinasyon | yok ettiği | koruduğu | gürültü (L1/L2) |
|---|---|---|---|
| ionosphere-free | iyonosfer | geometri, tam sayı olmayan ambiguity | $3.0\sigma$ |
| geometry-free | geometri, saatler, troposfer | iyonosfer, ambiguity'ler | $1.4\sigma$ |
| wide-lane | hiçbiri | $\lambda_{WL}$ = 86 cm, tam sayı $N_1-N_2$ | $5.7\sigma$ |
| Melbourne-Wübbena | geometri, saatler, troposfer, iyonosfer | $\lambda_{WL}N_{WL}$ ve bias'lar | $0.71\sigma_P$ |
| kod eksi taşıyıcı | geometri, saatler, troposfer | kod hataları, iyonosfer, ambiguity | $\sigma_P$ |

* $B = \lambda_{NL}N_1+\beta_{WL}N_{WL}$ eşitliği ionosphere-free ambiguity'yi iki tam sayıya ayırır.
* Alıcılar arasındaki tekli farklar uyduya ait olanı, ikili farklar alıcıya ait olanı da yok eder. İkili fark ambiguity'leri tam sayıdır. İkili farklar arasındaki korelasyon 0.5'tir.
* Uzaklığın alıcı konumuna göre türevi $-\mathbf u^\top$ vektörüdür.
* Saat ile kod bias'ı, ambiguity ile faz bias'ı ayrılamaz. Kestirilen ambiguity, $\lambda N$ artı bias'lardır.

## Alıştırmalar

**8.1** Bir uydu saati 100 µs ileri, alıcı saati 2 µs geridir. Uzaklık 22 000 km, $T$ = 5 m, $I$ ise L1'de 8 m'dir. Bias'ları ve gürültüyü ihmal edin. $N_1$ = 0 için $P_1$, $P_2$ ve $L_1$ değerlerini hesaplayın.

**8.2** Troposfer değiştiğinde iki kodun ionosphere-free kombinasyonunun $T$ ile aynı miktarda değiştiğini, alıcı hareket ettiğinde ise geometry-free kombinasyonun değişmediğini gösterin.

**8.3** 6.11 kısmında G07'nin kod ölçüleri `C1C` = 20 917 789.750 m ve `C2W` = 20 917 793.988 m idi. Ionosphere-free kombinasyonu ve L1'deki iyonosfer gecikmesini, ikisini de bias'sız hesaplayın. OSB(`C1C`) = $-1.594$ m ve OSB(`C2W`) = $-2.545$ m ile ne kadar değişirler?

**8.4** E5a (1176.45 MHz) ile E5b (1207.14 MHz) arasındaki wide-lane'in katsayılarını, gürültü çarpanını ve dalga boyunu hesaplayın. Bu kombinasyon metre cinsinden hassas konumlama için neden işe yaramaz, ama ambiguity çözümü için neden değerlidir?

**8.5** (8.21)'i wide-lane ve narrow-lane için türetin ve Melbourne-Wübbena kombinasyonunun iyonosferden bağımsız olduğunu gösterin.

**8.6** L1'de 9, L2'de 7 çevrimlik bir cycle slip oluyor. $L_{GF}$ ve $N_{WL}$ ne kadar değişir? İki kombinasyondan hangisi bunu yakalar?

**8.7** (Bilgisayar.) İki alıcı bir epokta 7 uydu gözlüyor. Tekli farkların tasarım matrisi $(-\mathbf u^\top 1)$ biçimindedir. Ölçüleri simüle edin. Saat bilinmeyeni içeren tekli farklardan kestirilen bazın, (8.36) matrisi kullanılan ikili farklardan kestirilenle aynı olduğunu, eşit ağırlıklı ikili farklardan kestirilenle ise aynı olmadığını gösterin.

**8.8** (Bilgisayar.) ZIMM'in test dosyasıyla bütün uydular için $MP_1$ ve $MP_2$ kombinasyonlarını (8.29) hesaplayın. Standart sapmalarını yükseklik açısı sınıflarına (veya sinyal gücü `S1C` sınıflarına) göre çizin ya da yazdırın. Ne buluyorsunuz?

## Nerede kullanılıyor

* `pygnsslab.positioning.ppp`: OSB uygulanmış ionosphere-free ölçüler (8.17), (8.22); uzaklık düzeltmeleri (Shapiro gecikmesi, uydu saati, antenler, wind-up, gelgitler); iyonosfer sütunu olmadan tasarım matrisi (8.38); Melbourne-Wübbena kombinasyonu. Bu kombinasyon, frekanslar arasında farklı olduklarında yok olmayan anten ofsetleri için düzeltilir.
* `pygnsslab.positioning.ppp_uc`: kestirilebilir parametreler (8.39), (8.40) ile kombine edilmemiş denklemler.
* `pygnsslab.positioning.ambiguity`: iki tam sayıya ayırma (8.32), `lam_nl` ve `beta`; `WidelaneArcs` Melbourne-Wübbena kombinasyonunun ortalamasını alır.
* `pygnsslab.io.bias`: `BiasData.code_osb`, `phase_osb`, `code_dsb`, hepsi metre cinsinden (çevrim birimindeki faz bias'ları dönüştürülür; GLONASS'ın FDMA frekanslarındakiler ise göz ardı edilir); eksik sinyaller için kurallar (`matching="lenient"` veya `"strict"`).
* `pygnsslab.models.satellite`: `shapiro_delay` (8.13), `sagnac_rotate`.
* `pygnsslab.gnss`: `iono_free_coefficients`, `wide_lane_wavelength`, `narrow_lane_wavelength`.
* `pygnsslab.preprocess.quality`: $MP_1$, $MP_2$ kombinasyonları; `pygnsslab.positioning.weighting.code_minus_carrier`: bütün bantlar için (8.29).
* `pygnsslab.positioning.relative`: ikili farklar.

Basitleştirme: OSB dosyası veya DSB yoksa hesap motorları kodları bias düzeltmesi yapmadan kullanır. O zaman bias'lar residual'lara, uyduların sinyalleri birbirinden farklıysa konuma da karışır.

## Okuma önerileri

* [Teunissen ve Montenbruck (2017)][teunissen-montenbruck-2017]: el kitabı, gözlem denklemlerini ve kombinasyonları en genel biçimiyle türetir.
* [Melbourne (1985)][melbourne-1985], [Wübbena (1985)][wubbena-1985]: ikisinin adını taşıyan kombinasyonun kaynağı.
* [Schaer (2018)][schaer-2018]: OSB ve DSB tanımlarıyla birlikte SINEX_BIAS formatı.
* [Schaer vd. (2021)][schaer-2021]: CODE ürünlerindeki kod ve faz bias'ları.
* [Odijk vd. (2016)][odijk-2016]: parametrelerin kestirilebilirliği, kestirilebilir birleşimlerin tablolarıyla.
* [Schaffrin ve Bock (1988)][schaffrin-bock-1988]: iki frekansın fazları için tek bir şema, fark almanın yol açtığı korelasyonlarla birlikte.
* [Yunck (1993)][yunck-1993]: bir ve iki frekans için kombinasyonlar, aralarında kod ile fazın ortalaması.
* [Kouba ve Héroux (2001)][kouba-heroux-2001]: PPP'nin gözlem denklemleri ve düzeltmeleri.

[blewitt-1990]: appendix-e-bibliography.md#blewitt-1990
[dach-2026]: appendix-e-bibliography.md#dach-2026
[estey-meertens-1999]: appendix-e-bibliography.md#estey-meertens-1999
[ge-2008]: appendix-e-bibliography.md#ge-2008
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kouba-heroux-2001]: appendix-e-bibliography.md#kouba-heroux-2001
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[romero-2020]: appendix-e-bibliography.md#romero-2020
[schaer-1999]: appendix-e-bibliography.md#schaer-1999
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[schaer-2021]: appendix-e-bibliography.md#schaer-2021
[schaffrin-bock-1988]: appendix-e-bibliography.md#schaffrin-bock-1988
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[villiger-2019]: appendix-e-bibliography.md#villiger-2019
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
[yunck-1993]: appendix-e-bibliography.md#yunck-1993
