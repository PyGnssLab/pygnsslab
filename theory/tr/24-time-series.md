# 24. Yıllar içinde koordinatlar

Üzerinde durduğumuz yer sabit değildir. Kıtalar yılda santimetrelerce kayar, buzulların eridiği yerlerde kara yükselir, su çekilen şehirler çöker, bir deprem bir istasyonu bir dakika içinde desimetrelerce oynatır. Bir istasyonun konumunu yıllar boyunca tekrar tekrar belirlersek bunların hepsini görebiliriz.
Bu bölüm, günlük konumlardan nasıl hız elde edildiğini, en önemlisi de bu hızı ne kadar iyi bildiğimizi anlatıyor. İkinci soru daha zordur. Bizi, ortalama almakla kaybolmayan bir gürültü türüne götürür.

Gerekenler: [15. bölümdeki](15-precise-point-positioning.md) (ya da 18 ve 22'deki) günlük konumlar, [3. bölümdeki](03-coordinates.md) yerel doğu, kuzey ve yukarı eksenleri ile levha hareketleri, [4. bölümdeki](04-least-squares.md) en küçük kareler.

## 24.1 Konumlardan zaman serisine

Seçilen her gün için istasyonun bir konumu vardır: günün bütün verileriyle yapılmış statik bir çözüm, $t_i$ epokunda (günün ortasında) yer merkezli $\mathbf r_i$ koordinatları olarak. 4 075 580.2399 m gibi sayılar bize pek bir şey söylemez. Bu yüzden bir referans konumu $\mathbf r_0$, örneğin ilk konumu,
seçiyor ve farkları yerel eksenlere döndürüyoruz:

```math
\begin{pmatrix}e_i\\n_i\\u_i\end{pmatrix}=\mathbf R_{\text{ENU}}\,(\mathbf r_i-\mathbf r_0) \tag{24.1}
```

Buradaki $\mathbf R_{\text{ENU}}$, 3. bölümün dönme matrisidir; $\mathbf r_0$ için bir kez hesaplanır ve sonra değiştirilmez. Sonuç üç *zaman serisidir*: doğu, kuzey ve yukarı. Bunlar birbiri ardına ele alınır. Aşağıda $y_i$, bunlardan herhangi birinin bir değeri anlamına gelir.

![Vanuatu'daki bir istasyonun dört yıllık aylık konumları ve hareket modeli](figures/ch24-port-vila.svg)

*pygnsslab ile ölçüldü: Port Vila (Vanuatu) istasyonunun ayda bir konumu ve bir sonraki kısmın hareket modeli. Levha hareketi istasyonu yılda 59 mm batıya taşıyor. 17 Aralık 2024'te bir deprem onu 44 mm batıya, 25 mm güneye ve 57 mm aşağıya kaydırdı.*

Şekil, olabilecek her şeyi gösteriyor. Düz bir trend. Her yıl yinelenen küçük dalgalar. Bir atlama. Ve saçılma.

## 24.2 Hareket modeli

Bir bileşeni, *trajectory model* de denen bir hareket modeliyle anlatıyoruz ([Bevis ve Brown, 2014][bevis-brown-2014]):

```math
y(t)=a+v\,(t-t_0)+\sum_{P}\left(c_P\cos\frac{2\pi t}{P}+s_P\sin\frac{2\pi t}{P}\right)+\sum_kg_k\,H(t-\tau_k)+\varepsilon(t) \tag{24.2}
```

* $a$, $t_0$ epokundaki konumdur; $v$ ise *hızdır*, en çok önemsediğimiz bilinmeyen budur.
* $P=1$ yıl ve $P=\frac12$ yıl periyotları üzerinden alınan toplamlar *mevsimlik hareketi* anlatır ([Blewitt ve Lavallée, 2002][blewitt-lavallee-2002]). Gerçek bir yıllık dalga saf bir sinüs değildir; ikinci periyot, yaz ile kışın farklı biçimde olmasına izin verir.
* $g_k$, bilinen $\tau_k$ zamanındaki bir *atlamadır* (step). $H(x)$, $x<0$ için 0, $x\ge0$ için 1'dir. Atlamalar anten değişince ya da bir depremde ortaya çıkar.
* $\varepsilon$ gürültüdür; bu bölümün yarısının konusu budur.

Zaman, 365.25 günlük yıllarla sayılır.

**Genlik ve faz.** Neden hem kosinüs *hem* sinüs? Genliği $C$ olan ve en büyük değerini $t_m$ zamanında alan bir dalga $C\cos(2\pi(t-t_m)/P)$ biçimindedir. Bu biçimde $t_m$ doğrusal olmayan bir yoldan girer. Toplam formülü şunu verir:

```math
C\cos\frac{2\pi(t-t_m)}{P}=\underbrace{C\cos\frac{2\pi t_m}{P}}_{c_P}\cos\frac{2\pi t}{P}+\underbrace{C\sin\frac{2\pi t_m}{P}}_{s_P}\sin\frac{2\pi t}{P} \tag{24.3}
```

Bu ifade $c_P$ ve $s_P$ için doğrusaldır. Dengelemeden sonra okunması kolay büyüklüklere geri dönülür:

```math
C=\sqrt{c_P^2+s_P^2},\qquad t_m=\frac{P}{2\pi}\,\mathrm{atan2}(s_P,c_P),\qquad
\sigma_C^2=\frac{1}{C^2}\begin{pmatrix}c_P&s_P\end{pmatrix}\mathbf Q_{cs}\begin{pmatrix}c_P\\s_P\end{pmatrix} \tag{24.4}
```

Son formül, $\partial C/\partial c_P=c_P/C$ ve $\partial C/\partial s_P=s_P/C$ türevleriyle yazılmış varyans yayılmasıdır.

**Tasarım matrisi.** Model bütün bilinmeyenler için doğrusaldır. Tek bir atlama varsa $t_i$ epokunun satırı şöyledir:

```math
\begin{pmatrix}1&t_i-t_0&\cos2\pi t_i&\sin2\pi t_i&\cos4\pi t_i&\sin4\pi t_i&H(t_i-\tau_1)\end{pmatrix} \tag{24.5}
```

Çözüm de 4. bölümdeki $\hat{\mathbf x}=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}\mathbf A^\top\mathbf R^{-1}\mathbf y$ çözümüdür. Uygulamaya ilişkin üç not:

* $t_0$ için en iyi yer serinin ortasıdır. O zaman offset ile hız neredeyse korelasyonsuz olur ve sayılar küçük kalır.
* İlk konumdan önceki ya da son konumdan sonraki bir atlama belirlenemez; aralarında veri bulunmayan iki atlama da belirlenemez. Böyle sütunlar başka sütunların doğrusal kombinasyonudur ve modele konmamalıdır.
* Modelden çok uzakta kalan konumlar, yani *outlier'lar* (kaba hatalı ölçüler), her şeyi bozar. Model kestirilir, residual'lar hesaplanır, tipik büyüklüklerinin beş katından büyük olanlar çıkarılır. Hiçbir şey değişmeyene kadar bu yinelenir. "Tipik büyüklüğün" kendisi outlier'lardan bozulmamalıdır. Bunun için
  mutlak residual'ların *medyanı* kullanılır. Normal dağılımlı değerlerde mutlak residual'ların yarısı $0.6745\sigma$ değerinden küçüktür, öyleyse:

```math
\hat\sigma=1.4826\cdot\mathrm{median}\,\lvert\hat v_i-\mathrm{median}(\hat v)\rvert,\qquad 1.4826=1/0.6745 \tag{24.6}
```

## 24.3 Bir hızın doğruluğu nedir? Basit yanıt

Gürültünün *beyaz* olduğunu varsayalım: farklı günlerin hataları birbirinden bağımsızdır ve standart sapmaları aynı $\sigma$ değeridir. Yalnız offset ve hıza bakıyoruz. Bir doğru için 4. bölüm şunu verir:

```math
\sigma_v=\frac{\sigma}{\sqrt{\sum_i(t_i-\bar t)^2}} \tag{24.7}
```

$N$ konum $T$ süresine eşit aralıklarla dağılmış olsun. $(t-\bar t)^2$ değerinin $T$ uzunluğundaki bir aralık üzerinden ortalaması $\frac1T\int_{-T/2}^{T/2}t^2dt=T^2/12$ olur. Buradan şu çıkar:

```math
\sigma_v\approx\frac{\sqrt{12}\,\sigma}{T\sqrt N} \tag{24.8}
```

Bir örnek: dört yıl boyunca her gün, $\sigma=4$ mm olan yükseklikler, $N=1461$. O zaman $\sigma_v=3.46\cdot4/(4\cdot38.2)=0.09$ mm/yıl bulunur. Kulağa harika geliyor. Ama bu değer yanlıştır, hem de beş ile on kat arasında. Nedenini 24.5 ile 24.8 arasındaki kısımlar açıklıyor.

## 24.4 Neden en az iki buçuk yıl?

Önce gürültüyle ilgisi olmayan başka bir tuzak. Hiç hızı olmayan bir istasyon yılda bir kez aşağı yukarı hareket etsin, $y=C\sin(2\pi t+\varphi)$. Onu $T$ süresince ölçüyor ve ölçülere bir doğru uyduruyoruz. Hangi hızı buluruz?

Zamanı ölçü süresinin ortasından sayıyoruz. Sık ve eşit aralıklı verilerde doğrunun eğimi, $\sum ty/\sum t^2$ ifadesinin integral hâlidir:

```math
\delta v=\frac{12}{T^3}\int_{-T/2}^{T/2}t\,C\sin(2\pi t+\varphi)\,dt \tag{24.9}
```

Toplam formülüne göre $\sin(2\pi t+\varphi)=\sin2\pi t\cos\varphi+\cos2\pi t\sin\varphi$ olur. $t\cos2\pi t$ çarpımı tek fonksiyondur ve integrali sıfırdır. Öteki parçanın kısmi integrasyonu şunu verir:

```math
\int_{-T/2}^{T/2}t\sin2\pi t\,dt=\left[-\frac{t\cos2\pi t}{2\pi}\right]_{-T/2}^{T/2}+\int_{-T/2}^{T/2}\frac{\cos2\pi t}{2\pi}dt=-\frac{T\cos\pi T}{2\pi}+\frac{\sin\pi T}{2\pi^2}
```

O hâlde en büyük hız hatası, yani en kötü $\varphi$ fazı için olanı, şöyledir:

```math
\lvert\delta v\rvert_{\max}=\frac{6C}{\pi T^2}\left\lvert\cos\pi T-\frac{\sin\pi T}{\pi T}\right\rvert \tag{24.10}
```

Yapısına bakın. $6C/(\pi T^2)$ çarpanı serinin uzunluğuyla hızla düşer. Mutlak değerin içi ise salınır. Tam yıllarda yaklaşık 1'dir, $\tan\pi T=\pi T$ olan yerlerde sıfırdır; bu yerler $T=1.43,\ 2.46,\ 3.47$ yıl dolayında, yani bir buçuk, iki buçuk ve üç buçuk yıldan biraz öncedir.

| $T$ [yıl] | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $C=1$ mm için hata [mm/yıl] | 4.86 | 1.91 | 0.18 | 0.48 | 0.04 | 0.21 | 0.12 | 0.08 |

5 mm'lik yıllık bir yükseklik sinyali varsa, bir yıllık veriden bulunan hız yılda 10 mm yanlış olabilir. İki buçuk yıl sonra bundan yılda yalnız 0.2 mm kalır; daha sonra da hata yılda yaklaşık 1 mm'yi hiç aşmaz.

Şöyle itiraz edilebilir: (24.2) mevsimlik terimleri zaten içeriyor, o hâlde bunlar hızı bozamaz. Mevsimlik hareket her yıl aynıysa bu doğrudur. Ama kısa bir seride bu ayrım zayıftır: bir yıl içinde trend ile dalga birbirine benzer. Ayrıca gerçek mevsimler birbirinden farklıdır.
[Blewitt ve Lavallée (2002)][blewitt-lavallee-2002] sorunu ayrıntılı inceledi ve bilimsel amaçla hız çıkarılabilecek en kısa seri olarak 2.5 yılı önerdi. Tam yıllara yarım yıl eklemenin yararına da dikkat çekti.

![Mevsimlik bir hareketin hızda yol açtığı hata, serinin uzunluğuna karşı](figures/ch24-annual-bias.svg)

*Yalnız bir doğru uydurulursa, genliği 1 mm olan yıllık bir hareketin yol açtığı en büyük hız hatası, (24.10) eşitliği. Kesikli çizgi $6/(\pi T^2)$ zarfıdır.*

## 24.5 Belleği olan gürültü

(24.8) formülünde $\sqrt N$ var. Bu, on kat çok konumun hızı üç kat iyileştireceğini öne sürer. Doğru olsaydı her günü 24 saate bölüp beş kat daha kazanabilirdik. Burada bir yanlışlık olduğunu herkes sezer. Komşu iki saatin hataları bağımsız değildir. Komşu iki gününkiler de değildir.

Günlük bir konumu birçok şey bozar: havadaki su buharı, yörünge hataları, ıslak ya da karlı yerden yansımalar, havanın ve suyun yer kabuğuna basıncı, antenin güneşte eğilen pilyesi. Her birinin saatlerden onlarca yıla uzanan kendi zaman ölçeği vardır. Hepsi birlikte *belleği* olan bir gürültü
üretir.

### Üç tür gürültü

Yararlı bir araç *güç spektrumudur*. Her seri, frekansları $f$ (yıldaki devir sayısı) farklı olan dalgaların toplamı olarak düşünülebilir. $P(f)$ spektrumu, her frekanstaki dalgaların ne kadar güçlü olduğunu söyler. Koordinatlarda, iyi bir yaklaşıklıkla, bir kuvvet yasası (power law) bulunur
([Williams, 2003][williams-2003]):

```math
P(f)=\frac{P_0}{f^{\,\kappa}} \tag{24.11}
```

Buradaki $\kappa$ sayısına *spektral indeks* denir. Üç tam sayı değerinin adı vardır.

* $\kappa=0$, **beyaz gürültü.** Bütün frekanslar eşit güçtedir. Her değer ötekilerden bağımsızdır. Ortalama almak işe yarar.
* $\kappa=2$, **random walk.** Her değer, bir önceki değer ile bağımsız bir adımın toplamıdır; her adımdan önce yazı tura atan bir yürüyüşçünün yeri gibi. Varyans zamanla sınırsız büyür.
* $\kappa=1$, **flicker noise.** İkisinin arasındadır. $f_1$ ile $f_2$ arasında $\int_{f_1}^{f_2}df/f=\ln(f_2/f_1)$ kadar güç içerir. Bu yalnız frekansların *oranına* bağlıdır: bir gün ile on gün arasındaki değişimler, bir yıl ile on yıl arasındakiler kadar büyüktür. İster bir aya ister on yıla bakın, flicker
  noise aynı görünür. Doğal bir zaman ölçeği yoktur.

[Zhang vd. (1997)][zhang-1997] Kaliforniya'daki bir ağın günlük konumlarını inceledi ve beyaz gürültü ile flicker noise karışımı buldu. Bu, o zamandan beri birçok kez doğrulandı; örneğin [Williams vd. (2004)][williams-2004] bunu 414 noktanın 954 serisiyle gösterdi.

![Saçılması aynı olan beyaz gürültü, flicker noise ve random walk](figures/ch24-noise.svg)

*Saçılması 1 mm olan, dört yıllık simüle edilmiş seriler. Beyaz gürültü sıfırın çevresinde oynar. Flicker noise'da yavaş dalgalar ve hiçbir anlamı olmayan görünür trendler vardır. Random walk uzaklaşıp gider. Düz çizgiler serilere uydurulan hızlardır; gerçek hız sıfırdır.*

### Bir hıza etkisi

**Random walk** için hesap kolaydır. Değerler eşit aralıklı olsun: $x_i=x_{i-1}+v\Delta t+w_i$; $w_i$ adımları bağımsızdır ve standart sapmaları $\sigma_w$ değeridir. O zaman $x_i-x_{i-1}$ farkları, $v\Delta t$ büyüklüğünün hepsi aynı ağırlıkta bağımsız ölçüleridir. En iyi kestirim bunların
ortalamasıdır:

```math
\hat v=\frac{1}{(N-1)\Delta t}\sum_{i=2}^N(x_i-x_{i-1})=\frac{x_N-x_1}{T} \tag{24.12}
```

İlk ile son arasındaki bütün değerler birbirini götürür. Hız hakkında hiçbir bilgi taşımazlar! Standart sapma şudur:

```math
\sigma_v=\frac{\sigma_w\sqrt{N-1}}{T}=\frac{\sigma_{rw}}{\sqrt T},\qquad \sigma_{rw}=\frac{\sigma_w}{\sqrt{\Delta t}} \tag{24.13}
```

$\sigma_{rw}$ (mm bölü $\sqrt{\text{yıl}}$ biriminde), gürültüyü örnekleme aralığından bağımsız olarak anlatır. Sonuç $N$ sayısına hiç bağlı değildir. Yılda daha çok konum ölçmek yararsızdır. Yalnız daha uzun bir seri işe yarar, o da ancak sürenin kareköküyle.

**Flicker noise** için bu kadar kısa bir çıkarım yoktur. Formülleri [Williams (2003)][williams-2003] veriyor. Aşağıda bunu sayısal olarak hesaplıyoruz. Sonuç: random walk'ta olduğu gibi doğruluk konum sayısına pek bağlı değildir ve yaklaşık $1/T$ ile iyileşir.

## 24.6 Flicker noise için bir reçete: kesirli fark alma

En küçük karelerde gürültüyle hesap yapabilmek için onun kovaryans matrisi gerekir. Bunun için güzel bir fikirden yararlanıyoruz ([Hosking, 1981][hosking-1981]).

$B$, bir seriyi bir adım geriye kaydıran operatör olsun: $Bx_i=x_{i-1}$. Random walk $x_i-x_{i-1}=w_i$ eşitliğini sağlar, yani:

```math
(1-B)\,x=w \tag{24.14}
```

Burada $w$ beyaz gürültüdür. Sözle söylersek: bir kez fark almak random walk'u beyaz gürültüye çevirir. Beyaz gürültü için fark almak gerekmez, $(1-B)^0x=w$. Flicker noise ortadadır. O hâlde onun farkını "yarım kez" alıyoruz:

```math
(1-B)^{\kappa/2}\,x=w\qquad\Rightarrow\qquad x=(1-B)^{-\kappa/2}\,w \tag{24.15}
```

Bir operatörün kesirli kuvveti ne anlama gelebilir? Onu, bir sayıyla yapıldığı gibi, kuvvet serisine açıyoruz. $\lvert z\rvert<1$ için binom serisi şöyledir:

```math
(1-z)^{-\kappa/2}=\sum_{i=0}^\infty h_iz^i \tag{24.16}
```

**Katsayılar.** $d=\kappa/2$ ve $F(z)=(1-z)^{-d}$ olsun. Türevi $F'=d(1-z)^{-d-1}$ olur, yani $(1-z)F'=dF$. Seriyi yerine koyuyor ve iki yandaki $z^{i-1}$ katsayılarını karşılaştırıyoruz:

```math
i\,h_i-(i-1)\,h_{i-1}=d\,h_{i-1}\qquad\Rightarrow\qquad h_0=1,\quad h_i=h_{i-1}\,\frac{i-1+\kappa/2}{i} \tag{24.17}
```

Gereken bundan ibarettir. Gürültünün bir değeri, şimdiki ve daha önceki bütün bağımsız bozucu etkilerin ağırlıklı toplamıdır:

```math
x_i=\sum_{j=0}^{i}h_j\,w_{i-j} \tag{24.18}
```

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| beyaz, $\kappa=0$ | 1 | 0 | 0 | 0 | 0 | 0 |
| flicker, $\kappa=1$ | 1 | 0.5 | 0.375 | 0.313 | 0.273 | 0.246 |
| random walk, $\kappa=2$ | 1 | 1 | 1 | 1 | 1 | 1 |

Beyaz gürültü her şeyi hemen unutur. Random walk hiçbir şeyi unutmaz. Flicker noise unutur, ama gittikçe daha yavaş: büyük $j$ için katsayılar $1/\sqrt{\pi j}$ gibi davranır. 2000 gün sonra her bozucu etkinin hâlâ %1.3'ü durur.

*Elde edilenin gerçekten spektrumu* $1/f^\kappa$ olan bir gürültü olduğu şöyle görülür. Bir $e^{\mathrm i\omega i}$ dalgası için $B$ kaydırması, $e^{-\mathrm i\omega}$ ile çarpmaktır. (24.15) filtresi dalganın genliğini $\lvert1-e^{-\mathrm i\omega}\rvert^{-\kappa/2}$ ile, gücünü de bunun karesiyle çarpar. Düşük frekanslarda
$\lvert1-e^{-\mathrm i\omega}\rvert=2\sin\frac\omega2\approx\omega$ olduğundan güç $\omega^{-\kappa}$ olur. Spektrumu sabit olan beyaz gürültü, (24.11) spektrumlu gürültüye dönüşür.

**Kovaryans matrisi.** (24.18) eşitliğini bütün epoklar için $\mathbf x=\mathbf U\mathbf w$ diye yazıyoruz. Üçgen matris ve kovaryansların yayılmasından çıkan sonuç şöyledir:

```math
\mathbf U=\begin{pmatrix}h_0&0&0&\cdots\\h_1&h_0&0&\cdots\\h_2&h_1&h_0&\cdots\\\vdots&\vdots&\vdots&\ddots\end{pmatrix},\qquad
\mathrm{Cov}(\mathbf x)=\mathbf U\,(\sigma_w^2\mathbf I)\,\mathbf U^\top=\sigma_w^2\,\mathbf J,\qquad \mathbf J=\mathbf U\mathbf U^\top \tag{24.19}
```

Koordinat serileri için bu matrisi kullananlar arasında [Bos vd. (2008)][bos-2008] da vardır.

**Eksik günler** sorun değildir. $\mathbf U$, ilk günden son güne kadar *bütün* günler için, konumu olmayanlar için de kurulur, çünkü bozucu etkiler sürer. Sonra yalnız verisi olan günlerin satırları tutulur. Kalan satırlar $\mathbf U_s$ ise $\mathbf J_s=\mathbf U_s\mathbf U_s^\top$ olur.

**Geçmiş.** (24.18) ilk epokta başlar, sanki istasyonun geçmişi yokmuş gibi. Gerçekte gürültü ilk konumdan çok önce başlamıştır. Toplamı çok daha erkenden başlatabilirdik, ama ne kadar erkenden? Flicker noise'da geçmiş uzadıkça $x_i$ değerinin varyansı sınırsız büyür, çünkü $h_j^2\approx1/(\pi j)$ karelerinin
sonlu bir toplamı yoktur. Çıkış yolu şudur: $x_i$ değerinin varyansına ihtiyacımız yok. Her zaman bir $a$ offset'i kestirildiğinden yalnız konumların *farkları* önemlidir. Bir farkın varyansı ise geçmiş sonsuz olsa bile sonludur. Ona şu adı veriyoruz:

```math
D_k=E\left[(x_{i+k}-x_i)^2\right] . \tag{24.20}
```

Bunu spektrumdan hesaplıyoruz. Varyansı $\sigma_w^2$ olan beyaz gürültü, $-\pi$ ile $\pi$ arasındaki her $\omega$ frekansında aynı $\sigma_w^2/2\pi$ gücünü taşır. $\kappa=1$ ile (24.15) filtresi, az önce gördüğümüz gibi, gücü $1/(2\sin\frac{\lvert\omega\rvert}2)$ ile çarpar. $k$ adımlık fark almak da gücü
$\lvert1-e^{-\mathrm ik\omega}\rvert^2=4\sin^2\frac{k\omega}2$ ile çarpar. Varyans, gücün bütün frekanslar üzerinden toplamıdır. $u=\omega/2$ ile:

```math
D_k=\frac{\sigma_w^2}{2\pi}\int_{-\pi}^{\pi}\frac{4\sin^2\frac{k\omega}2}{2\sin\frac{\lvert\omega\rvert}2}\,d\omega=\frac{4\sigma_w^2}{\pi}\int_0^{\pi/2}\frac{\sin^2ku}{\sin u}\,du .
```

İntegral $k$ üzerinden adım adım çözülür. $\sin^2ku-\sin^2(k-1)u=\sin((2k-1)u)\sin u$ özdeşliği, $k-1$ değerinden $k$ değerine geçmenin $\int_0^{\pi/2}\sin((2k-1)u) du=\frac1{2k-1}$ eklediğini gösterir. Öyleyse:

```math
D_k=\frac{4\sigma_w^2}{\pi}\left(1+\frac13+\frac15+\dots+\frac1{2k-1}\right) . \tag{24.21}
```

Flicker noise'un bütün sırrı bu tek satırdadır. Beyaz gürültüde, ne kadar beklenirse beklensin, $D_k=2\sigma^2$ olur. Random walk'ta $D_k=k \sigma_w^2$, yani süreyle orantılıdır (ilk konumdan önce olanlar o zaman yalnız bir sabittir). Flicker noise'da toplam $\frac12\ln k$ gibi büyür: bir günden bir aya
2.7 kat, bir aydan dört yıla 1.7 kat daha.

Şimdi yine bir kovaryans matrisine dönüyoruz. $\mathbf D$ matrisi $D_{\lvert i-j\rvert}$ değerlerini içersin; $\mathbf H=\mathbf I-\frac1n\mathbf1\mathbf1^\top$ de bir vektörden ortalamasını çıkarsın ($\mathbf1$ birlerden oluşan bir sütundur). Değerlerin olağan bir $\mathbf C$ kovaryans matrisi olsaydı
$D_{ij}=C_{ii}+C_{jj}-2C_{ij}$ olurdu. İki yandan $\mathbf H$ ile çarpılınca ilk iki terim yok olur, çünkü her biri bir satır ya da bir sütun boyunca sabittir. Geriye şu kalır:

```math
\sigma_w^2\,\mathbf J=-\tfrac12\,\mathbf H\,\mathbf D\,\mathbf H , \tag{24.22}
```

Bu, ortalaması çıkarılmış gürültünün kovaryans matrisidir. Çıkarmakla hiçbir şey yitirilmez. Bir hızın (ya da bir genliğin veya bir atlamanın) kestirimi, katsayılarının toplamı sıfır olan bir $\sum_i l_iy_i$ toplamıdır, çünkü bütün konumlara eklenen bir sabit onu değiştirmemelidir; bu yüzden ortalamanın etkisi
yoktur. Yalnız offset'in anlamı değişir: gürültü artık serideki kendi ortalamasından başlayarak sayılır.

Eksik günler yine sorun değildir: $D_k$, iki konum arasındaki gün sayısı için alınır. Geçmiş ne kadar önemlidir? Birkaç yıllık günlük ve haftalık konumlarda (24.19) ile verilen hız belirsizliği, (24.22) ile verilenden yaklaşık %10, aylık konumlarda yaklaşık %5 küçüktür. Bu fazla değildir, ama hep yanlış yöndedir. Bu
yüzden (24.22) eşitliğini kullanıyoruz.

Artık bir hızın belirsizliğini üç gürültü türü için de hesaplayabiliriz; saçılma hepsinde 1 mm:

```python
import numpy as np

def design(t, steps=()):
    """(24.5): offset, velocity, annual and semi-annual oscillation, steps; t in years."""
    columns = [np.ones_like(t), t - 0.5 * (t[0] + t[-1])]
    for period in (1.0, 0.5):
        columns += [np.cos(2 * np.pi * t / period), np.sin(2 * np.pi * t / period)]
    return np.column_stack(columns + [(t >= s).astype(float) for s in steps])

def difference(kappa, k):
    """Variance of the difference of two values k steps apart, k = 0, 1, 2, ...; for kappa = 1 (24.21)."""
    if kappa == 0:
        return 2.0 * (k > 0)
    if kappa == 2:
        return 1.0 * k
    return np.concatenate([[0.0], 4 / np.pi * np.cumsum(1 / (2.0 * k[1:] - 1))])

def covariance(kappa, day, scaled=True):
    """(24.22) for positions at the given days; scaled: with a mean variance of 1 about the mean value.
    The added constant, which the offset takes up, makes the matrix invertible."""
    D = difference(kappa, np.arange(day[-1] - day[0] + 1))[np.abs(day[:, None] - day[None, :])]
    J = -0.5 * (D - D.mean(axis=0) - D.mean(axis=1)[:, None] + D.mean())
    return (J / np.mean(np.diag(J)) if scaled else J) + 1.0

print("standard deviation of the velocity [mm/yr] for a scatter of 1 mm")
print("years  positions   white   flicker   random walk")
for years, every in ((4, 30), (4, 7), (4, 1), (8, 7), (16, 7)):                  # every 30, 7 or 1 days
    day = np.arange(0, int(years * 365.25), every)
    A = design(day / 365.25)
    s = [np.sqrt(np.linalg.inv(A.T @ np.linalg.solve(covariance(kappa, day), A))[1, 1]) for kappa in (0, 1, 2)]
    print(f"{years:4d}   {day.size:6d}     {s[0]:.3f}    {s[1]:.3f}      {s[2]:.3f}")
```

```text
standard deviation of the velocity [mm/yr] for a scatter of 1 mm
years  positions   white   flicker   random walk
   4       49     0.127    0.277      0.615
   4      209     0.061    0.260      0.613
   4     1461     0.023    0.256      0.613
   8      418     0.021    0.123      0.306
  16      835     0.008    0.059      0.153
```

İlk üç satırı okuyun: otuz kat çok konum, hızı beyaz gürültüde 5.6 kat, flicker noise'da %8 iyileştirir, random walk'ta hiç iyileştirmez. Sonra 2., 4. ve 5. satırlara bakın: dört kat uzun bir seri beyaz gürültüde 8 kat (sabit örnekleme sıklığında $T^{3/2}$), flicker noise'da 4.4 kat (yaklaşık $T$), random walk'ta
4 kat daha iyidir. (Burada *saçılma* 1 mm'de tutulmuştur. Verilen bir $\sigma_{rw}$ ile saçılma serinin uzunluğuyla büyür ve kazanç, (24.13) eşitliğindeki gibi, yalnız 2 kat olur.)

Uygulama için iki sonuç çıkar. **Önemli olan konum sayısı değil, serinin uzunluğudur.** Ayrıca flicker noise açısından haftada bir konum, hatta ayda bir konum, neredeyse günde bir konum kadar iyidir. Gerçek konumlarda beyaz gürültü de vardır; o, ortalama alınca azalır ve bu yüzden daha çok konum yine de yarar sağlar.
Ne kadar yarar sağladığını 24.12 kısmı gösteriyor.

## 24.7 Fark eder mi? Bir deneme

Her biri dört yıl boyunca günlük konumlardan oluşan 300 seri simüle ediyoruz. Hepsinde yılda 12 mm hız, mevsimlik hareket, 2 mm beyaz gürültü ve ilk konumdan on bir yıl önce başlamış, $\sigma_w=1.5$ mm olan flicker noise var. Her seri için hızı iki kez kestiriyoruz: bir kez olağan en küçük karelerle (beyaz gürültü), bir kez de
$\mathbf R=4\mathbf I+2.25\mathbf J$ kovaryans matrisiyle (birimi mm², $\mathbf J$ (24.22) eşitliğinden). Sonra formüllerin vaat ettiğini gerçekte olanla karşılaştırıyoruz.

```python
rng = np.random.default_rng(24)
n, past = 4 * 365, 4000
t = 20 + np.arange(n) / 365.25                                  # years since 2000
A = design(t)
truth = np.array([0.0, 12.0, 3.0, 0.0, 1.0, 0.0])               # mm, mm/yr
h = np.ones(n + past)
for i in range(1, n + past):                                    # (24.17)
    h[i] = h[i - 1] * (i - 0.5) / i

def flicker(n):
    return np.convolve(h, rng.normal(size=n + past))[past:n + past]

Y = np.column_stack([A @ truth + 1.5 * flicker(n) + rng.normal(0, 2.0, n) for _ in range(300)])

J = covariance(1, np.arange(n), scaled=False)
residuals = Y - A @ np.linalg.lstsq(A, Y, rcond=None)[0]
scatter = np.sqrt(np.sum(residuals ** 2) / (300 * (n - A.shape[1])))
print(f"scatter of the daily positions about the model: {scatter:.1f} mm")

for name, R in (("white noise only ", scatter ** 2 * np.eye(n)), ("white and flicker", 4 * np.eye(n) + 2.25 * J)):
    WA = np.linalg.solve(R, A)
    Q = np.linalg.inv(A.T @ WA)
    v = (Q @ WA.T @ Y)[1]                                       # velocities of all series
    print(f"{name}: stated {np.sqrt(Q[1, 1]):.2f} mm/yr, true scatter of the velocities {v.std():.2f} mm/yr")
```

```text
scatter of the daily positions about the model: 3.0 mm
white noise only : stated 0.07 mm/yr, true scatter of the velocities 0.61 mm/yr
white and flicker: stated 0.61 mm/yr, true scatter of the velocities 0.56 mm/yr
```

İki yöntemin verdiği hızların kalitesi neredeyse aynıdır. Doğru ağırlıklar yalnız %6 kazandırır. Ama kendi doğrulukları hakkında söyledikleri bambaşkadır. Olağan en küçük kareler dokuz kat yanılır. Ona inanan, var olmayan hareketler "keşfeder". Flicker noise ile verilen değer doğrudur: 300 seri gerçek saçılmayı ancak
%4 dolayında bir doğrulukla belirler; 0.56 ile 0.61 arasındaki fark da bunun iki katı kadardır. (Kovaryans matrisinden tam olarak hesaplanınca standart sapmalar olağan en küçük kareler için yılda 0.65 mm, doğru ağırlıklar için 0.61 mm olur.) Gürültü (24.19) eşitliğindeki gibi ilk konumla başlatılırsa verilen değer 0.54 olur.

![Kestirilen 300 hızın dağılımı ve verilen belirsizlikle karşılaştırması](figures/ch24-velocities.svg)

*Simülasyon: 300 serinin hızları (gerçek değer yılda 12 mm). Turuncu: beyaz gürültülü en küçük karelerin vaat ettiği dağılım. Mavi: flicker noise ile vaat edilen dağılım.*

Bu çarpan örneklemeye ve modele bağlıdır. Aylık konumlarda yalnız beyaz gürültü varsaymak daha az, yaklaşık 1.5 kat yanıltır, çünkü bağımsız olduğu öne sürülen konumların sayısı daha azdır.

## 24.8 Gürültüyü kestirmek: en büyük olabilirlik

Denemede gürültüyü biliyorduk. Gerçekte flicker noise payının ne kadar büyük olduğunu serinin kendisinden bulmamız gerekir ([Zhang vd., 1997][zhang-1997]; [Bos vd., 2008][bos-2008]). Kovaryans matrisini şöyle yazıyoruz:

```math
\mathbf R=\sigma^2\,\mathbf R_p,\qquad \mathbf R_p=(1-p)\,\mathbf I+p\,\mathbf J' \tag{24.23}
```

$\mathbf J'$, $\mathbf J$ matrisinin ortalama varyansı 1 olacak biçimde ölçeklenmiş hâlidir (yukarıdaki programdaki gibi, serinin ortalamasına göre). $p$, *flicker noise'un varyanstaki payıdır*, 0 ile 1 arasında bir sayıdır. Ek bilinmeyenler yalnız $\sigma^2$ ve $p$ olur.

**Olabilirlik.** Hangi $p$ en iyi uyar? Soruyu tersinden soruyoruz: verilen bir $p$ için, elimizdeki veriler ne kadar olasıdır? Normal dağılımlı gürültüde ölçülerin olasılık yoğunluğu şudur:

```math
L=\frac{1}{(2\pi)^{n/2}\sqrt{\det\mathbf R}}\,\exp\left(-\tfrac12\,\mathbf v^\top\mathbf R^{-1}\mathbf v\right),\qquad \mathbf v=\mathbf y-\mathbf A\mathbf x \tag{24.24}
```

*En büyük olabilirlik* (maximum likelihood) yöntemi, $L$ değerini en büyük yapan parametreleri alır. Sabit bir $\mathbf R$ için bu, $\mathbf v^\top\mathbf R^{-1}\mathbf v$ ifadesinin en küçük olması demektir: en küçük kareler. $L$ artık buna ek olarak farklı $\mathbf R$ matrislerini de karşılaştırır. Logaritma alıyor ve
$\det(\sigma^2\mathbf R_p)=\sigma^{2n}\det\mathbf R_p$ eşitliğini kullanıyoruz:

```math
\ln L=-\tfrac12\left(n\ln\sigma^2+\ln\det\mathbf R_p+\frac{\mathbf v^\top\mathbf R_p^{-1}\mathbf v}{\sigma^2}\right)+\text{sabit} \tag{24.25}
```

$\sigma^2$ değişkenine göre türev $\hat\sigma^2=\mathbf v^\top\mathbf R_p^{-1}\mathbf v/n$ için sıfırdır. O zaman son terim $n$ sabitine eşit olur ve yalnız ilk ikisi kalır. Bu ikisi yarışır: $\mathbf R_p$ residual'ları iyi açıklıyorsa $\ln\sigma^2$ küçülür; determinant ise her şeye izin verecek bir matrisin
bedelidir.

Kısa seriler için bir iyileştirme gerekir. Hareket modelinin $u$ bilinmeyeni aynı verilere uydurulduğu için residual'lar fazla küçüktür. Bunu, $n$ yerine $n-u$ ile böldüğümüz 4. bölümden biliyoruz. (24.25) eşitliğinin buna karşılık gelen düzeltilmiş biçimi *kısıtlanmış* (restricted) olabilirliktir
([Patterson ve Thompson, 1971][patterson-thompson-1971]); onu çıkarımını yapmadan veriyoruz:

```math
\ln L_r=-\tfrac12\left((n-u)\ln\hat\sigma^2+\ln\det\mathbf R_p+\ln\det(\mathbf A^\top\mathbf R_p^{-1}\mathbf A)\right),\qquad \hat\sigma^2=\frac{\hat{\mathbf v}^\top\mathbf R_p^{-1}\hat{\mathbf v}}{n-u} \tag{24.26}
```

**Bir hile hesap süresini kısaltır.** (24.26) çok sayıda $p$ değeri için, her seferinde büyük bir matrisin tersiyle hesaplanmalıdır. $\mathbf J'$ matrisini bir kez özvektörlerine ve özdeğerlerine ayırıyoruz: $\mathbf J'=\mathbf V\boldsymbol\Lambda\mathbf V^\top$. $\mathbf V\mathbf V^\top=\mathbf I$ olduğundan:

```math
\mathbf R_p=\mathbf V\bigl((1-p)\,\mathbf I+p\,\boldsymbol\Lambda\bigr)\mathbf V^\top \tag{24.27}
```

Bu, *her* $p$ için geçerlidir. $\mathbf V^\top\mathbf A$ tasarım matrisiyle birlikte dönüştürülmüş $\mathbf V^\top\mathbf y$ ölçüleri bağımsızdır. Varyansları $1-p+p\lambda_i$ olur. Her $p$ için geriye yalnız basit bir ağırlıklı en küçük kareler hesabı kalır.

**Hangi $p$ değerini almalıyız?** Ayda bir alınmış 48 değerden oluşan bir seri $p$ değerini kötü belirler. Olabilirlik eğrisi yassıdır ve maksimumu rastlantıyla 0'da da 0.9'da da olabilir. Maksimum alınıp gerçekmiş gibi kullanılırsa hızın belirsizliği bazen fazlasıyla küçük çıkar. *Bütün* $p$ değerlerini, her birine
olabilirliği kadar ağırlık vererek kullanmak daha iyidir (*model averaging*, modeller üzerinden ortalama; [Hoeting vd., 1999][hoeting-1999]):

```math
w_k=\frac{L_r(p_k)}{\sum_jL_r(p_j)},\qquad \hat{\mathbf x}=\sum_kw_k\hat{\mathbf x}_k,\qquad
\mathbf Q=\sum_kw_k\left(\mathbf Q_k+(\hat{\mathbf x}_k-\hat{\mathbf x})(\hat{\mathbf x}_k-\hat{\mathbf x})^\top\right) \tag{24.28}
```

Kovaryans matrisinin iki parçası vardır: matrislerin ortalaması ve çözümlerin kendi aralarındaki saçılması. (İstatistikte buna toplam varyans yasası denir: bir büyüklüğün varyansı, tek tek durumlardaki varyanslarının ortalaması ile ortalamalarının varyansının toplamıdır.)

İşte tek bir haftalık seri için kestirimin tamamı, pygnsslab'ınkiyle karşılaştırmalı olarak:

```python
def fit(t, y, steps=(), shares=np.linspace(0, 0.95, 20)):
    """Motion model with an unknown share of flicker noise."""
    A = design(t, steps)
    n, u = A.shape
    lam, V = np.linalg.eigh(covariance(1, np.round((t - t[0]) * 365.25).astype(int)))
    A_, y_ = V.T @ A, V.T @ y
    x, Q, logl = [], [], []
    for p in shares:
        w = 1 / (1 - p + p * lam)
        N = A_.T @ (w[:, None] * A_)
        x.append(np.linalg.solve(N, A_.T @ (w * y_)))
        s2 = np.sum(w * (y_ - A_ @ x[-1]) ** 2) / (n - u)
        Q.append(s2 * np.linalg.inv(N))
        logl.append(-0.5 * ((n - u) * np.log(s2) - np.log(w).sum() + np.linalg.slogdet(N)[1]))
    weight = np.exp(np.array(logl) - max(logl))
    weight /= weight.sum()
    x = np.array(x)
    mean = weight @ x
    Q = sum(w * (q + np.outer(z - mean, z - mean)) for w, q, z in zip(weight, Q, x))
    return mean, np.sqrt(np.diag(Q)), weight @ shares, weight

from pygnsslab.timeseries import fit_component

n = 208                                                         # four years, one position per week
t = 20 + 7 * np.arange(n) / 365.25
y = design(t) @ truth + 1.5 * flicker(7 * n)[::7] + rng.normal(0, 2.0, n)
x, sigma, share, weight = fit(t, y)
print(f"velocity {x[1]:.3f} +- {sigma[1]:.3f} mm/yr, share of flicker noise {share:.2f}")
print("weights of the shares 0.0, 0.1, ... 0.9:", np.round(weight[::2], 2))
c = fit_component(t, y)
print(f"pygnsslab {c.velocity:.3f} +- {c.velocity_sigma:.3f} mm/yr, share {c.flicker:.2f}")
c = fit_component(t, y, flicker=0.0)
print(f"white     {c.velocity:.3f} +- {c.velocity_sigma:.3f} mm/yr")
```

```text
velocity 11.259 +- 0.660 mm/yr, share of flicker noise 0.56
weights of the shares 0.0, 0.1, ... 0.9: [0.   0.01 0.02 0.05 0.07 0.09 0.09 0.08 0.06 0.04]
pygnsslab 11.259 +- 0.660 mm/yr, share 0.56
white     11.312 +- 0.185 mm/yr
```

Bizim birkaç satırımız ile yazılım aynı sonucu veriyor. Ağırlıklara bakın: 208 konumla bile pay ancak kabaca biliniyor. (Gürültü 0.58 payla simüle edilmişti.) Belirsizlikleri de karşılaştırın. Hız yılda 0.7 mm hatalıdır; bu, flicker noise'lu çözümün bir standart sapmasıdır. Beyaz gürültülü çözüm de aynı miktarda
hatalıdır, ama yılda 0.2 mm doğruluk iddia eder ve bu değerin neredeyse dört katı kadar şaşar.

## 24.9 Modelsiz bir hız: eğimlerin medyanı

Modeller yanlış olabilir. Kimsenin fark etmediği bir atlama, bir outlier, değişen mevsimler: hepsi hıza karışır. Başka varsayımlara dayanan ikinci bir kestirim iyi bir sınamadır. [Blewitt vd. (2016)][blewitt-2016] basit olduğu kadar robust olan bir yöntem önerdi ve ona MIDAS adını verdi.

Aralarında *bir yıl* bulunan bütün konum çiftlerini alın ve her çiftin eğimini hesaplayın:

```math
s_{ij}=\frac{y_j-y_i}{t_j-t_i},\qquad t_j-t_i\approx1\ \text{yıl} \tag{24.29}
```

Periyodu bir yıl ya da yarım yıl olan bir hareketin iki uçtaki değeri aynıdır; biçimi ne olursa olsun farkta yok olur. Hızın kestirimi bütün eğimlerin **medyanıdır**, yani ortadaki değer.

Medyan yanlış değerlere pek tepki vermez. Tek bir konumdaki bir outlier yalnız onu içeren çiftleri bozar. $\tau$ zamanındaki, büyüklüğü ne olursa olsun bir atlama da yalnız onun iki yanında kalan çiftleri bozar: $\tau$ anından önceki bir yıl içinde başlayanları. $T$ uzunluğundaki bir seride bu, bütün
çiftlerin $1/(T-1)$ kadarıdır; $T=4$ yıl için üçte biri. Bozulanlar yarıdan az olduğu sürece medyan sağlamların arasında kalır. Bozulan eğimlerin hepsi aynı yanda bulunduğu için medyan biraz kayar. Bunu azaltmak için medyana uzaklığı iki standart sapmayı ($\sigma$, (24.6) eşitliğinden) aşan bütün eğimler çıkarılır ve medyan yeniden hesaplanır.

**Belirsizlik.** $n$ tane bağımsız ve normal dağılımlı değerin medyanının standart sapması $\sqrt{\pi/2}\sigma/\sqrt n=1.2533\sigma/\sqrt n$ olur. Medyanın doğruluğu ortalamanınkinden %25 düşüktür; robust olmanın bedeli budur. (Bir medyanın varyansı $1/(4nf^2)$ olur; burada
$f=1/(\sigma\sqrt{2\pi})$, ortadaki yoğunluktur.) Ama eğimler bağımsız değildir: her konum, bir kez başta bir kez sonda olmak üzere, yaklaşık iki çiftte yer alır. Her çift, [Blewitt vd. (2016)][blewitt-2016] çalışmasındaki gibi, zamanın iki yönünde de sayılırsa her konum dört çiftte yer alır; bu yüzden orada
eğim sayısı 4'e bölünür. Konumların belleği olduğu için sonuç bir de deneyimle bulunmuş 3 çarpanıyla çarpılır:

```math
\sigma_v=3\cdot1.2533\,\frac{\hat\sigma_s}{\sqrt{n/4}} \tag{24.30}
```

Bu kural günlük konumlar için yapılmıştır. Hataları birbirine daha az bağlı olan aylık konumlar için fazla kötümserdir.

Bütün güçlükleri bir arada içeren bir örnek: kimsenin fark etmediği 10 mm'lik bir atlama ve beş outlier.

```python
def median_of_slopes(t, y, tolerance=0.05):
    s = []
    for i in range(t.size):
        j = np.argmin(np.abs(t - t[i] - 1.0))
        if abs(t[j] - t[i] - 1.0) <= tolerance:
            s.append((y[j] - y[i]) / (t[j] - t[i]))
    s = np.array(s)
    spread = lambda s: 1.4826 * np.median(np.abs(s - np.median(s)))
    for _ in range(2):
        s = s[np.abs(s - np.median(s)) <= 2 * spread(s)]
    return np.median(s), 3 * np.sqrt(np.pi / 2) * spread(s) / np.sqrt(s.size / 2)       # every pair counted once

rng = np.random.default_rng(7)
y = design(t) @ truth + 0.5 * flicker(n) + rng.normal(0, 1.0, n)
bad = y + 10.0 * (t >= 21.9)
bad[rng.choice(n, 5, replace=False)] += 60.0
for name, series in (("clean series        ", y), ("step and outliers   ", bad)):
    line = np.linalg.lstsq(design(t), series, rcond=None)[0][1]
    print(f"{name} true 12.0, least squares {line:5.2f}, median of slopes {median_of_slopes(t, series)[0]:5.2f} mm/yr")
```

```text
clean series         true 12.0, least squares 12.43, median of slopes 12.41 mm/yr
step and outliers    true 12.0, least squares 15.41, median of slopes 12.15 mm/yr
```

## 24.10 Atlamalar

Hızın yanlış çıkmasının en yaygın nedeni unutulmuş bir atlamadır. Ne kadar yanlış? Serinin $q$ kadarlık bölümü geçtiğinde $g$ büyüklüğünde bir atlama olsun. Bir doğru uyduruyor ve (24.9) eşitliğini sinüsün yerine atlamayı koyarak kullanıyoruz. Ortadan sayılınca atlama $\tau=(q-\frac12)T$ zamanındadır:

```math
\delta v=\frac{12}{T^3}\int_{\tau}^{T/2}t\,g\,dt=\frac{6g}{T^3}\left(\frac{T^2}{4}-\tau^2\right)=\frac{6g}{T}\,q\,(1-q) \tag{24.31}
```

Serinin ortasında, yani $q=\frac12$ için, bu $1.5g/T$ eder. Dört yıllık bir seride 10 mm'lik bir atlama hızı yılda 3.8 mm bozar; bu, bir levhanın içindeki tektonik hareketlerin çoğundan büyüktür.

**Bilinen atlamalar.** Ölçü dosyalarında antenin tipi yazar. Anten değişirse bir atlama beklenmelidir, çünkü hiçbir kalibrasyon kusursuz değildir ([11. bölüm](11-antennas.md)). Depremler kataloglarda listelenir. (24.2) içinde böyle her tarih kendi bilinmeyenini alır. Bunun doğruluk olarak bir bedeli vardır: beyaz
gürültüde ortadaki bir atlama hızın belirsizliğini iki katına çıkarır, çünkü iki yarı o zaman yalnız ortak bir eğimde birleşebilir. Bu yüzden atlamalar gereksiz yere konmamalıdır.

**Bilinmeyen atlamalar.** Bunlar aranabilir. İki konum arasındaki her aralığa sırayla bir deneme atlaması koyun, modeli uydurun ve residual'ların saçılmasının ne kadar azaldığını not edin; örneğin üç bileşenin geometrik ortalaması olarak:

```math
F(\tau)=\left(\prod_{c=e,n,u}\frac{\hat\sigma_c(\text{atlamasız})}{\hat\sigma_c(\text{atlama: }\tau)}\right)^{1/3} \tag{24.32}
```

En büyük $F$ 1'den belirgin biçimde büyükse, diyelim 1.5'i aşıyorsa, orada bir şey olmuştur. Flicker noise ve random walk da küçük görünür atlamalar üretir; bu yüzden sınır fazla düşük olmamalıdır. Ayrıca hızdaki bir değişim bu teste atlama gibi görünür. Test yalnız bir ipucudur. Bir insanın seriye bakıp nedeni
bulması gerekir. Kör bir denemede, uzmanların bulduğu atlamalar neredeyse her zaman programların bulduklarından daha iyi hızlar verdi ([Gazeaux vd., 2013][gazeaux-2013]).

```python
def step_search(t, y):
    def spread(steps):
        A = design(t, steps)
        v = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
        return np.sqrt(v @ v / (t.size - A.shape[1]))
    trial = 0.5 * (t[1:] + t[:-1])[3:-3]
    factor = [spread([]) / spread([s]) for s in trial]
    return trial[np.argmax(factor)], max(factor)

when, factor = step_search(t, y + 10.0 * (t >= 21.9))
print(f"with a step at 21.90: found at {when:.2f}, scatter smaller by the factor {factor:.2f}")
when, factor = step_search(t, y)
print(f"without a step:       best at  {when:.2f}, scatter smaller by the factor {factor:.2f}")
```

```text
with a step at 21.90: found at 21.91, scatter smaller by the factor 2.44
without a step:       best at  22.96, scatter smaller by the factor 1.09
```

**Bir depremden sonra** yer hareket etmeyi sürdürür; önce hızlı, sonra gittikçe yavaşlayarak, aylarca ya da yıllarca. Önceki ve sonraki hız da aynı değildir. (24.2) modeli bunu içermez. Logaritmik ya da üstel terimler gerekirdi ([Altamimi vd., 2023a][altamimi-2023a]); ya da düpedüz iki ayrı seri, biri olaydan
önceki, öteki olaydan çok sonraki zaman için.

## 24.11 Hız, neye göre?

Konum gibi hız da bir referans ister. PPP'den gelen günlük konumlar, uydu yörüngelerinin ve saatlerinin referans çerçevesindedir; örneğin ITRF2020'yi izleyen IGS20'dedir ([3. bölüm](03-coordinates.md)). Bu çerçevede hiçbir levha durağan değildir.

**Yatay hareket** büyük ölçüde levha hareketidir, $\mathbf v=\boldsymbol\omega\times\mathbf r$. Tablo, pygnsslab ile ölçülen hızları (2022 ile 2026 arasında ayda bir konum) ITRF2020'nin levha hareketi modelinden gelenlerle karşılaştırıyor ([Altamimi vd., 2023b][altamimi-2023b]); birim mm/yıl:

| istasyon | levha | ölçülen doğu, kuzey, yukarı | levha modeli doğu, kuzey |
|---|---|---|---|
| Potsdam, Almanya | Avrasya | 19.6, 14.9, 0.7 | 19.1, 15.0 |
| Kiruna, İsveç | Avrasya | 16.2, 14.5, 7.0 | 16.4, 14.0 |
| Matera, İtalya | Avrasya'nın güney kenarına yakın | 23.8, 18.8, 1.3 | 22.3, 14.6 |
| Kourou, Fransız Guyanası | Güney Amerika | $-5.3$, 11.7, $-1.2$ | $-5.0$, 11.7 |
| Libreville, Gabon | Afrika (Nubya) | 22.2, 18.8, 0.0 | 22.2, 18.3 |
| Cocos Adaları | Avustralya | 43.4, 51.2, $-1.9$ | 43.4, 50.0 |
| Port Vila, Vanuatu | Pasifik levhasının kenarında | $-59.1$, 6.7, $-2.7$ | $-57.8$, 28.4 |

Levhaların iç kısımlarında ölçü ile model yılda yaklaşık bir milimetre düzeyinde uyuşuyor. Kenarlarda uyuşmuyor: orada levhalar deforme olur ve jeofizikçilerin aradığı da bu farktır. Bir harita ya da bir şantiye için ise değişmeyen koordinatlar istenir. ETRS89 gibi bölgesel çerçeveler bu amaçla kendi levhalarıyla birlikte
hareket eder ([Altamimi ve Collilieux, 2024][altamimi-collilieux-2024]).

**Düşey hareket** küçüktür ve birçok nedeni vardır. İskandinavya'nın karası buzul çağından sonra hâlâ yükseliyor ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 37. bölüm); Kiruna yılda 7 mm yükselir. İzlanda, buzulları kütle yitirdiği için yükseliyor: Höfn'de 2022 ile 2026 arası için yılda 16 mm ölçtük;
2021'den önceki verilerden çıkarılan resmî hız ise yılda 10 mm'dir. Su, petrol ya da gaz çekilen, genç çökellerin sıkıştığı yerlerde zemin çöker. Yanardağlar yeri yukarı ve aşağı oynatır. Yükseklik aynı zamanda doğruluğu en düşük bileşendir, çünkü uydular yalnız yukarımızdadır ve yükseklik troposferle korelasyonludur
([9. bölüm](09-troposphere.md)).

**Mevsimlik hareket** büyük ölçüde yer kabuğunun değişen yüklere verdiği elastik yanıttır: hava basıncı, topraktaki su, kar, büyük nehirlerin su düzeyi ([van Dam vd., 2001][van-dam-2001]). Yükseklik için yıllık genlikleri istasyonların çoğunda 1 ile 5 mm arasında, Kourou'da 8 mm bulduk; Kourou, mevsimlik su kütleleri
çok büyük olan Amazon havzasından uzak değildir. Okyanus *gelgitlerinin* yüklemesi günlük çözümde düzeltilir ([12. bölüm](12-tides.md)). Hava ve su yükleri genellikle düzeltilmez ve seride kalır ([Petit ve Luzum, 2010][petit-luzum-2010], 7. bölüm). Görünür mevsimlik hareketin bir bölümü hiç hareket değildir:
troposferin ve yörüngelerin hataları da yılı izler. [Ray vd. (2008)][ray-2008] uydulara ait periyotlar buldu. GPS'in yörünge düzlemleri Güneş'e göre aynı duruma 351 günde döner; birçok serinin spektrumunda bu periyot ve kesirleri görülür.

**Çerçevenin kendisi de değişir.** Analiz merkezleri yeni bir referans çerçevesine geçince bütün koordinatlar atlar; örneğin CODE'unkiler 27 Kasım 2022'de IGS20'ye geçişte. Bir seri böyle bir tarihi aşıyorsa eski bölümü dönüştürmek, onu yeni ürünlerle yeniden işlemek ya da bir atlama koymak gerekir.

## 24.12 Neler ölçüldü?

**Kaç gün?** Beyaz gürültü, flicker noise ve bilinen bir atlama içeren, dört yıllık simüle edilmiş seriler; 24.8 kısmındaki gibi çözümlendi:

| konumlar | hızın gerçek hatası | verilen | atlamanın hatası |
|---|---:|---:|---:|
| ayda bir | 1.06 mm/yıl | 0.99 mm/yıl | 2.3 mm |
| haftada bir | 0.84 mm/yıl | 0.81 mm/yıl | 1.6 mm |
| günde bir | 0.72 mm/yıl | 0.71 mm/yıl | 1.1 mm |

(Simüle edilen seri sayısı 1200, 600 ve 160.) Verilen doğruluk, onda birden küçük bir farkla tutuyor. Gürültüyü iyi belirleyen günlük konumlarda, simülasyonun doğruluğu içinde tam tutuyor. Aylık konumlarda flicker noise'un payı belirsiz kalır. Bütün paylar üzerinden alınan ortalama o zaman bir uzlaşmadır: flicker noise çoksa verilen değer
fazla küçüktür (simülasyonlarımızda %20'ye kadar), flicker noise azsa fazla büyüktür. Otuz kat hesap süresi hızı üçte bir iyileştirir. Bir atlamanın tarihi ve büyüklüğü için günlük konumlar daha değerlidir.

**Gerçek istasyonlar.** On iki istasyon, Aralık 2022 ile Kasım 2026 arasında ayda bir gün; bütün günleri kullanan bir analiz merkezinin koordinatlarıyla karşılaştırıldı (CODE; [Dach vd., 2026][dach-2026]):

| | doğu | kuzey | yukarı |
|---|---:|---:|---:|
| hızların farkı, RMS [mm/yıl] | 0.12 | 0.24 | 0.61 |
| günlük konumların farkı, saçılma [mm] | 1.1 | 1.1 | 3.7 |

İkisi birbirinden bağımsız değildir, çünkü aynı yörüngeleri ve saatleri kullanırlar. IGS20 çerçevesinin hızları bağımsızdır, ama 2021'den önceki verilerden belirlenmiştir ([Altamimi vd., 2023a][altamimi-2023a]). Bunlardan farklar yılda 0.5, 0.5 ve 0.8 mm çıktı (mutlak değerlerin medyanı); yatay bileşenlerde bu, verilen
belirsizliklerin bir buçuk katıdır. Üç istasyon yılda 4 mm'den çok saptı. Üçünün de nedeni yerin kendisindedir: Port Vila (depremler), Reykjavik (batıdaki yarımadada volkanik huzursuzluk) ve Höfn (daha hızlı yükselme).

**Bir model hatası hareket gibi görünebilir.** Ekvatora yakın istasyonlarda kuzey bileşeni 3 ile 5 mm arasında fazla kuzeyde çıktı. Nedeni, iyonosferin düzeltilmemiş olan ikinci mertebeden etkisiydi ([10. bölüm](10-ionosphere.md)). Güneş'in etkinliği yıllar içinde değiştiğinden böyle bir hata da değişir ve sahte bir hıza dönüşür,
burada yılda 0.4 mm'ye kadar.

## 24.13 Sık yapılan hatalar

* **Uydurulan bir doğrunun standart sapmasına inanmak.** Günlük konumlarda beş ile on kat fazla küçüktür.
* **Bir yıllık veriden hız yayımlamak.**
* **Haftada bir gün yetecekken on yılın bütün günlerini işlemek** ve sonra residual'ları incelemeye zaman bulamamak.
* **Çözümleri karıştırmak**, yani farklı ayarlarla, ürünlerle ya da referans çerçeveleriyle yapılmış olanları tek seride toplamak. Her değişiklik bir atlama ya da bir trenddir.
* **Residual'lar güzel görünene kadar modeli genişletmek.** Her atlama ve her ek periyot hızdan da bir şey alır.
* **Residual'lardaki yavaş dalgaları yorumlamak.** Flicker noise'da bunlar her zaman vardır.
* **Farklı çerçevelerdeki hızları karşılaştırmak.** Yılda 25 mm'lik fark Avrupa'nın hareketidir.
* **Bir depremin ötesine ekstrapolasyon yapmak** ya da önceki ve sonraki hızın aynı olduğunu varsaymak.

## Özet

* Doğu, kuzey ve yukarı eksenlerine döndürülmüş günlük konumlar offset, hız, yıllık ve yarı yıllık salınım ile atlamalarla anlatılır. Model doğrusaldır.
* Beyaz gürültüde $\sigma_v=\sqrt{12}\sigma/(T\sqrt N)$ olur. Gerçek koordinatlar flicker noise içerir. O zaman belirleyici olan serinin uzunluğudur, konum sayısının önemi azdır.
* Genliği $C$ olan mevsimlik bir hareket hızı $6C/(\pi T^2)$ değerine kadar bozabilir. Seriler 2.5 yıldan uzun olmalıdır.
* Kuvvet yasasına uyan gürültü, $(1-B)^{-\kappa/2}$ filtresinden geçmiş beyaz gürültüdür. Katsayıları $h_i=h_{i-1}(i-1+\kappa/2)/i$ bağıntısından bulunur, kovaryans matrisi $\mathbf J=\mathbf U\mathbf U^\top$ olur. Çok önce başlamış flicker noise için matris, farkların varyansından (24.21) bulunur.
* Flicker noise'un payı en büyük olabilirlik ile kestirilir; kısa serilerde bütün paylar üzerinden, olabilirlikleriyle ağırlıklandırılmış ortalama alınır.
* Aralarında bir yıl bulunan çiftlerin eğimlerinin medyanı robust bir ikinci kestirimdir. Mevsimler için model gerektirmez, outlier'lardan ve tek tek atlamalardan pek etkilenmez.
* Unutulmuş bir $g$ atlaması hızı $1.5g/T$ değerine kadar bozar.
* Bir hız bir çerçeveye göredir. ITRF'te her levha hareket eder; düşey hareketin birçok nedeni vardır.

## Alıştırmalar

**24.1** Bir dengeleme yıllık hareket için $c_1=-2.1$ mm ve $s_1=1.4$ mm veriyor. Genliği ve en büyük değerin tarihini hesaplayın. (Zaman 1 Ocak'tan başlayarak sayılıyor.)

**24.2** Haftalık yüksekliklerde $\sigma=5$ mm olan beyaz gürültü var. (24.8) 3 yıl ve 10 yıl sonra hangi $\sigma_v$ değerini vaat eder? Bu formüle göre yılda 0.1 mm için ne kadar süre ölçmek gerekir? Flicker noise için hangi yanıtları verirdiniz? 24.6 kısmındaki tabloyu 5 mm'ye ölçekleyerek kullanın.

**24.3** Bir istasyonda genliği 6 mm olan yıllık bir yükseklik sinyali var. 1 yıllık, 1.5 yıllık, 2 yıllık ve 4 yıllık veriye bir doğru uydurulursa hız ne kadar yanlış olabilir? İki yıldan uzun ölçemeyecek olsaydınız dört süreden hangisini seçerdiniz?

**24.4** (Kanıt) (24.31) eşitliğini, eşit aralıklı $N$ konum, ortada bir atlama ve büyük $N$ için integral kullanmadan çıkarın: doğrunun eğimini $\sum(t_i-\bar t)y_i/\sum(t_i-\bar t)^2$ ifadesinden hesaplayın.

**24.5** (Kanıt) Üç epok için flicker noise'un $\mathbf J$ kovaryans matrisini (24.17) ve (24.19) eşitliklerinden elle hesaplayın. Sonra random walk için $J_{ij}$ elemanının $i$ ve $j$ sayılarından küçük olanı olduğunu gösterin.

**24.6** 8 mm'lik unutulmuş bir atlama (a) 3 yıllık, (b) 10 yıllık bir seride, ikisinde de ortada bulunuyor. Uydurulan bir doğrudan bulunan hızın hatası ne kadardır? 24.9 kısmındaki eğimlerin ne kadarı bozulmuştur?

**24.7** (Bilgisayar) 24.7 kısmındaki denemeyi haftada bir konum içeren sekiz yıllık bir seriyle yineleyin. Beyaz gürültüyle bulunan belirsizlik şimdi olması gerekenden kaç kat küçüktür? (Flicker katsayıları bir haftalık adımlara aittir. $\sigma_w=2.5$ mm seçin.)

**24.8** (Bilgisayar) 24.9 kısmındaki örneğe, birinciden bir yıl sonra, ters yönde ikinci bir unutulmuş atlama ekleyin. İki kestirime ne olur? Açıklayın.

## Nerede kullanılıyor

* `timeseries.CoordinateSeries` konumları tutar; `enu` (24.1) eşitliğidir, `equipment_changes` anten ve alıcı değişikliklerini listeler, `suggest_step` 1.5 sınırıyla (24.32) aramasıdır.
* `timeseries.fit_component` tek bir bileşenin hareket modelini kestirir: 5 sınırıyla outlier'lar (24.6), $p=0, 0.05, \dots, 0.95$ payları, kısıtlanmış olabilirlik (24.26) ve ortalama (24.28). `_flicker`, var olan günler için $\mathbf J'$ matrisini (24.21) ve (24.22) eşitliklerinden hesaplar; `_solve` ise tek bir ağırlıklı dengelemeyi.
* `timeseries.robust_velocity`, 24.9 kısmını her çifti iki yönde de sayarak ve 0.05 yıl toleransla uygular.
* `pipeline.coordinate_series` ve `pygnsslab series` komutu günlük konumları hesaplar, varsayılan olarak her anten değişikliğinde bir atlamayla. `frames.plate_velocity` bir levhanın hareketini verir.

Yazılımın basitleştirmeleri: yalnız beyaz gürültü ve flicker noise, random walk yok; üç bileşen birbirinden bağımsız; mevsimlik hareket her yıl aynı; depremlerden sonraki hareket yok; hava ve su yüklemesi düzeltilmiyor.

## Okuma önerileri

* [Blewitt ve Lavallée (2002)][blewitt-lavallee-2002]: yıllık sinyaller ve hızlar; 2.5 yılın gerekçesi.
* [Zhang vd. (1997)][zhang-1997]: günlük konumlardaki gürültü.
* [Williams (2003)][williams-2003]: kuvvet yasasına uyan her tür gürültü için hız belirsizlikleri.
* [Hosking (1981)][hosking-1981]: kesirli fark alma.
* [Bos vd. (2008)][bos-2008]: uzun seriler için hızlı en büyük olabilirlik kestirimi.
* [Blewitt vd. (2016)][blewitt-2016]: eğimlerin medyanı (MIDAS).
* [Ray vd. (2008)][ray-2008]: serilerde uydulardan gelen periyotlar.
* [Altamimi vd. (2023a)][altamimi-2023a], [Altamimi vd. (2023b)][altamimi-2023b]: ITRF2020 referans çerçevesi ve levha hareketi modeli.

[altamimi-2023a]: appendix-e-bibliography.md#altamimi-2023a
[altamimi-2023b]: appendix-e-bibliography.md#altamimi-2023b
[altamimi-collilieux-2024]: appendix-e-bibliography.md#altamimi-collilieux-2024
[bevis-brown-2014]: appendix-e-bibliography.md#bevis-brown-2014
[blewitt-2016]: appendix-e-bibliography.md#blewitt-2016
[blewitt-lavallee-2002]: appendix-e-bibliography.md#blewitt-lavallee-2002
[bos-2008]: appendix-e-bibliography.md#bos-2008
[dach-2026]: appendix-e-bibliography.md#dach-2026
[gazeaux-2013]: appendix-e-bibliography.md#gazeaux-2013
[hoeting-1999]: appendix-e-bibliography.md#hoeting-1999
[hosking-1981]: appendix-e-bibliography.md#hosking-1981
[patterson-thompson-1971]: appendix-e-bibliography.md#patterson-thompson-1971
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[ray-2008]: appendix-e-bibliography.md#ray-2008
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[van-dam-2001]: appendix-e-bibliography.md#van-dam-2001
[williams-2003]: appendix-e-bibliography.md#williams-2003
[williams-2004]: appendix-e-bibliography.md#williams-2004
[zhang-1997]: appendix-e-bibliography.md#zhang-1997
