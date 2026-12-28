# 20. GLONASS ve öteki özel durumlar

[17](17-integer-ambiguities.md) ile [19](19-ppp-ar.md) arasındaki bölümler, söylenmeden geçilen iki varsayıma dayanır: Bir uydu sisteminin bütün uyduları
aynı frekansta yayın yapar ve hepsi alıcıdan aynı şekilde geçer. Uyduların çoğu için bu doğrudur. Bu bölüm
istisnaları ele alıyor: her uydusu kendi frekansını kullanan GLONASS; kodu ve saatleri farklı davranan eski BeiDou
uyduları; üçüncü frekansı bir türlü durulmayan bir GPS uydu serisi; bir de aynı sistemin uydularını
farklı biçimlerde izleyen alıcılar. Her durumda aynı üç soruyu soruyoruz: Farklı olan nedir?
Bu, denklemlere ne yapar? Nasıl giderilir?

Bu bölüm için [8. bölümdeki](08-observation-equations.md) kombinasyonları, [17. bölümdeki](17-integer-ambiguities.md) tam sayı kestirimini,
[18. bölümdeki](18-baselines.md) bazları, 20.9 kısmı için de [19. bölümdeki](19-ppp-ar.md) PPP tam sayı ambiguity'lerini bilmek gerekir.

## 20.1 Uyduları ayırt etmenin iki yolu

Alıcı bütün uyduları aynı anda duyar. Bu sesleri ayırmanın iki yolu vardır.

* **Kod bölmesi** (CDMA): Bütün uydular aynı frekansta, her biri kendi koduyla yayın yapar. Alıcı bir uyduyu, onun koduyla
  korelasyon yaparak bulur ([6. bölüm](06-signals.md)). GPS, Galileo, BeiDou ve QZSS böyle çalışır.
* **Frekans bölmesi** (FDMA): Bütün uydular aynı kodu kullanır, ama radyo istasyonları gibi her biri kendi frekansında yayın yapar. GLONASS'ın
  burada G1 ve G2 dediğimiz eski sinyalleri böyle çalışır.

Her GLONASS uydusunun $-7$ ile $+6$ arasında bir *frekans kanalı numarası* $k$ vardır. Uydunun yayın yaptığı frekanslar şunlardır ([GLONASS ICD][glonass-icd]):

```math
f_1(k) = 1602\ \mathrm{MHz} + k\cdot 562.5\ \mathrm{kHz}, \qquad f_2(k) = 1246\ \mathrm{MHz} + k\cdot 437.5\ \mathrm{kHz} \tag{20.1}
```

Uydu sayısı 24'tür, kanal numarası ise yalnızca 14 tanedir. Aynı yörüngenin karşılıklı iki yanındaki iki uydu bir numarayı paylaşır ([GLONASS ICD][glonass-icd]). Aralarında
her zaman Dünya bulunduğu için yerdeki bir kullanıcı ikisini hiçbir zaman birlikte alamaz. Yörüngedeki bir kullanıcı için bu sorun olurdu, yerdeki için değildir.

Frekansı bağıl bir $\delta$ adımıyla yazmak işe yarar:

```math
f(k) = f_0(1+k\delta), \qquad \delta = \frac{562.5\ \mathrm{kHz}}{1602\ \mathrm{MHz}} = \frac{437.5\ \mathrm{kHz}}{1246\ \mathrm{MHz}} = \frac{1}{2848} = 3.511\times10^{-4} \tag{20.2}
```

İki bandın $\delta$ değeri aynıdır ve bir tam sayının tersidir. Bu küçük rastlantı 20.3 kısmında işimize yarayacak.
İki frekansın oranı her kanalda $f_1/f_2 = 1602/1246 = 9/7$ olur.

Dalga boyu $\lambda = c/f$ bağıntısından çıkar. $k\delta$ en çok 0.0025 olduğu için $1/(1+k\delta)\approx 1-k\delta$ açılımını kullanabiliriz:

```math
\lambda(k) = \frac{\lambda_0}{1+k\delta} \approx \lambda_0 - \lambda_0\delta\,k \tag{20.3}
```

| bant | $k=0$ için $\lambda_0$ | $k=-7$ için $\lambda$ | $k=+6$ için $\lambda$ | kanal başına adım $\lambda_0\delta$ |
|---|---:|---:|---:|---:|
| G1 | 187.136 mm | 187.597 mm | 186.743 mm | 0.0657 mm |
| G2 | 240.604 mm | 241.197 mm | 240.098 mm | 0.0845 mm |

Komşu kanalların dalga boyları arasındaki fark milimetrenin onda birinden azdır. Zararsız görünür. Neden zararsız olmadığını
bir sonraki kısım gösteriyor.

Yeni GLONASS uyduları, bütün uydularda ortak olan frekanslarda CDMA sinyalleri de yayar ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 8. bölüm). Bu sinyaller için
sonraki kısımlarda anlatılanların hiçbirine gerek yoktur.

## 20.2 Birinci sonuç: ikili fark tek bir dalga boyunun katı değildir

İki alıcı arasındaki bir bazı ele alıyor ve bir $i$ uydusu için rover eksi base farkını kuruyoruz ([18. bölümdeki](18-baselines.md) *tekli fark*).
Formüller kısa kalsın diye geometrinin ve atmosferin zaten çıkarıldığını varsayıyor, $\Delta$ işaretini de
yazmıyoruz: **20.2 ile 20.7 arasındaki kısımlarda bütün büyüklükler iki alıcı arasındaki farklardır.** Fazda, metre cinsinden, geriye
şu kalır:

```math
x_i = \lambda_i N_i + d + \varepsilon_i \tag{20.4}
```

Burada $N_i$ bir tam sayıdır; $d$ ise alıcıların saat farkını ve faz bias'larının farkını içerir. $d$ bütün
uydular için aynıdır.

Kod bölmesinde bütün dalga boyları eşittir, $\lambda_i=\lambda$. $i$ uydusu ile bir $r$ referans uydusu arasındaki
fark şöyledir:

```math
x_i - x_r = \lambda(N_i-N_r)
```

(Burada ve aşağıda gürültü yazılmamıştır.) Bilinmeyen bir tam sayı, $N_i-N_r$, ve bilinen bir dalga boyu: 17. bölümdeki yöntemlerin istediği tam da budur.

Frekans bölmesinde aynı adım şunu verir:

```math
x_i - x_r = \lambda_i N_i - \lambda_r N_r = \lambda_i(N_i-N_r) + (\lambda_i-\lambda_r)N_r \tag{20.5}
```

Ortak $d$ kısmı yine yok oldu. Ama referans uydunun $N_r$ tam sayısı kaybolmadı ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 26. bölüm). Çok küçük bir çarpanla,
$\lambda_i-\lambda_r$ ile çarpılmış olarak orada duruyor. Üstelik $N_r$ ihmal edilebilecek küçük bir sayı değildir: İki alıcının saymaya başladığı
keyfi değerdir. Bu değer $10^6$ ise son terim komşu kanallarda 66 m eder.

**Sayılarla bir örnek.** $r$ uydusunun kanalı $0$ ve $N_r=1000$, $i$ uydusunun kanalı $+5$ ve $N_i=1007$ olsun. O zaman
$\lambda_r = 187.1364$ mm ve $\lambda_i=186.8084$ mm olur. İkili fark $186.8084\times1007-187.1364\times1000 = 979.7$ mm eder. Bunu $\lambda_i$ ile bölünce
5.24 çıkar. 7 çıkmasını bekliyorduk, bir tam sayıya yakın bile olmayan bir değer bulduk. Eksik kısım $(\lambda_i-\lambda_r)\times1000=-328$ mm'dir.

### Datum tam sayısı

Çözüm, referans tam sayıya bir değer vermektir. Kodun ambiguity'si olmadığı için, kodun tekli farkı $d$ değerini bize yaklaşık bir metre doğrulukla söyler.
Böylece bulunan

```math
n_r = \mathrm{round}\left(\frac{x_r - \hat d}{\lambda_r}\right) \tag{20.6}
```

değeri gerçek $N_r$ değerine yakındır, ama genellikle ona eşit değildir. $n_r$ sayısına *datum tam sayısı* (datum integer) diyoruz (datum, geri kalan her şeyi ondan başlayarak ölçmek için
üzerinde anlaşılan şeydir). (20.5)'te $N_r$ yerine bunu koyuyor ve sol tarafa geçiriyoruz:

```math
\frac{x_i - x_r + \lambda_r n_r}{\lambda_i} = n_i \tag{20.7}
```

$n_r=N_r$ ise sağ taraf $N_i$ tam sayısıdır. Datum $M$ çevrim (cycle) yanlışsa, yani $n_r=N_r+M$ ise ne olur? O zaman $n_i$ değeri, $N_i+M$ artı küçük bir
kalan olarak çıkar. (20.5)'e $N_i=n_i-M$ ve $N_r=n_r-M$ yazıyoruz:

```math
x_i - x_r = \lambda_i n_i - \lambda_r n_r - M(\lambda_i-\lambda_r)
\approx \lambda_i n_i - \lambda_r n_r + M\lambda_0\delta\,(k_i-k_r) \tag{20.8}
```

Son adımda (20.3) kullanıldı. Demek ki yanlış bir datum, **kanal numarasıyla doğrusal** değişen bir hata bırakır. Kanal başına ve çevrim başına bu hata G1'de
0.066 mm, G2'de 0.085 mm'dir. $M=5$ (bir metrelik kod hatası) ve olabilecek en büyük aralık olan 13 kanal için
4 mm, yani 0.02 çevrim eder. Bunu kimse fark etmez.

Kısacası datumun doğru olması gerekmez. Yalnızca değişmemesi gerekir: Ark sürdükçe $n_r$ değiştirilmemelidir.

## 20.3 Hangi tam sayılar kestirilebilir?

Bilmediğimiz bir tam sayıyı kendimizin seçebilmesi tuhaf görünür. Bilgi mi kayboluyor? Bu kısım kesin yanıtı veriyor. (Soruyu en genel haliyle [Teunissen, 2019][teunissen-2019] ele alır: Frekans bölmeli bir sistemin ikili farklarını,
kod bölmeli bir sistemin ikili farklarına neredeyse benzeyecek ve tam sayıları kestirilebilecek biçimde yazar.) İlk okuyuşta bu kısmı atlayabilirsiniz.

(20.2)'ye göre her frekans, $F$ kanal adımının (G1'de 562.5 kHz) tam katıdır: $f_i = q_iF$; buradaki tam sayı $q_i=2848+k_i$ değeridir. $\Lambda=c/F$
olsun; bu G1'de 532.96 m'dir. O zaman $\lambda_i=\Lambda/q_i$ olur. (20.4)'ü çevrim cinsinden yazıyoruz:

```math
\phi_i = \frac{x_i}{\lambda_i} = N_i + q_i\,\frac{d}{\Lambda} \tag{20.9}
```

Bilinmeyen gerçel sayı $d$, her uyduyu $q_i$ ile orantılı bir miktar kaydırır. Aradığımız, $c_i$ katsayıları tam sayı olan ve
$d$ içermeyen $\sum_i c_i\phi_i$ kombinasyonlarıdır. Koşul şudur:

```math
\sum_i c_i q_i = 0 \tag{20.10}
```

Bu sağlanırsa $\sum_i c_i\phi_i=\sum_i c_iN_i$, hiçbir varsayım yapmadan kestirilebilen bir tam sayıdır.

**İki uydu.** (20.10) koşulu $c_i q_i=-c_r q_r$ olmasını gerektirir. $q_i$ ile $q_r$ sayılarının ortak böleni yoksa en küçük çözüm $c_i=q_r$, $c_r=-q_i$ olur.
$q_rN_i-q_iN_r$ kombinasyonu gerçekten bir tam sayıdır. Ama katsayılar 2848 dolayındadır. Fazların gürültüsünü
$2848\sqrt2\approx4000$ ile çarparlar: 0.01 çevrim, 40 çevrim olur. Metre cinsinden bakılırsa, (20.5) ikili farkının alabileceği değerler arasındaki uzaklık yalnızca
$\Lambda/(q_iq_r)=0.066$ mm'dir. Tam sayı vardır, ama hiçbir alıcı onu hiçbir zaman bulamaz.

**Üç uydu.** Şimdi çok daha iyi bir çözüm var. Şunları alalım:

```math
c_i = k_j-k_l,\qquad c_j=k_l-k_i,\qquad c_l=k_i-k_j \tag{20.11}
```

Üçünün toplamı sıfırdır, $c_ik_i+c_jk_j+c_lk_l$ de sıfırdır (çarpıp açınca görülür). $q=2848+k$ olduğu için (20.10) koşulu sağlanır. Katsayılar
küçük sayılardır. $1, 2, 3$ kanalları için, işareti değiştirince, $\phi_1-2\phi_2+\phi_3$ elde ederiz; bunun gürültüsü tek bir fazın gürültüsünün yalnızca $\sqrt6$
katıdır.

**Çok sayıda uydu.** $m$ uydu varsa $d$ içermeyen $m-1$ bağımsız kombinasyon vardır. Bunların $m-2$ tanesini, hem bir sabitten hem de $k$ ile doğrusal değişen bir
kısımdan arınmış ve katsayıları küçük olacak biçimde seçebiliriz. Sonuncusu umutsuzdur: O bir birim değişince fazlar kanal başına yalnızca 0.066 mm değişir,
bu da gürültülerinin çok altındadır. Bunu, $m-1$ ikili farkın hepsinin işe yarar tam sayılar olduğu kod bölmesiyle
karşılaştırın. **Frekans bölmesinin bedeli bir tam sayıdır.** Yerine datumun geçtiği tam sayı
işte budur.

Bu sayım, $d$ hakkında hiçbir şey bilinmiyorsa geçerlidir. 20.2 kısmında $d$ değerini koddan biliyorduk. (20.9)'da $d$ değerindeki 1 m hata kanal başına 0.002 çevrim eder; bu yüzden herhangi iki uydunun
$\phi_i-\phi_r$ farkı da bir tam sayıya yakındır ve $m-1$ farkın hepsi kullanılabilir. Ama bu ancak kanal numarasıyla doğrusal değişen başka bir bilinmeyen yoksa böyledir.

Aynı şey başka türlü de söylenebilir. Bütün tam sayıları şu kurala göre değiştirelim:

```math
N_i \rightarrow N_i + M + n\,k_i, \qquad M, n\ \text{tam sayı} \tag{20.12}
```

(20.3)'e göre $x_i$ değerindeki değişim $\lambda_0M+(n\lambda_0-M\lambda_0\delta)k_i$ olur; bundan ayrıca birkaç milimetrelik $n\lambda_0\delta k_i^2$ terimi çıkarılır. Değişim, $d$ içinde
gizlenen bir sabit ile $k_i$ ile doğrusal değişen bir kısımdan oluşur. Modelde $k$ ile doğrusal değişen bir bilinmeyen varsa ([Banville vd., 2013][banville-2013]) veri, bu iki
tam sayı takımını artık birbirinden ayıramaz. Şimdi böyle bir bilinmeyenle karşılaşacağız.

## 20.4 İkinci sonuç: farklı marka alıcılar

İki alıcı aynı markaysa yukarıdaki yöntemler yeter. Markalar farklıysa, her şey anlatıldığı gibi yapılsa bile GLONASS ambiguity'leri bir türlü tam sayı
olmaz. İkili farklarda, kanal numarasıyla çok iyi bir yaklaşıklıkla doğrusal değişen ek bir kısım vardır
([Wanninger, 2012][wanninger-2012]):

```math
x_i = \lambda_i N_i + d + \gamma\,k_i \tag{20.13}
```

$\gamma$, bazın *frekanslar arası bias eğimidir* (inter-frequency bias rate) ve birimi kanal başına metredir: bir alıcının $\gamma_{\mathrm{rover}}$ eğimi eksi öbürünün
$\gamma_{\mathrm{base}}$ eğimi. Aynı marka alıcılar arasında eğimler birbirini götürür. Farklı markalar arasında ise kanal başına
birkaç santimetreye varan farklar vardır ([Wanninger, 2012][wanninger-2012]). Kanal başına 25 mm, 13 kanalda 33 cm olur, yani neredeyse iki dalga boyu.

### Nereden gelir

İlk akla gelen şüpheli, farklı frekansları farklı geciktiren alıcı filtreleridir. [Sleewaegen vd. (2012)][sleewaegen-2012] asıl nedenin çok daha basit olduğunu gösterdi:
Bir alıcının kodu ile fazı tam olarak aynı ana ait değildir. Bu etkiyi, şimdiye kadar öğrendiklerimizle
türetebiliriz.

Fazların ortak kısmı $d$, kodların ortak kısmı $d_P$ olsun. Kod ve faz aynı anda ölçülseydi ikisi de aynı saat farkına eşit
olurdu. Eşit olmadıklarını varsayalım ve metre cinsinden $B=d-d_P$ diyelim. (20.6)'da $\hat d$ değerini
koddan alıyoruz. O zaman datum tam sayısı $N_r$ değil, şu olur:

```math
n_r = \frac{x_r-d_P}{\lambda_r} = N_r + \frac{B}{\lambda_r}, \qquad\text{yani}\quad M=\frac{B}{\lambda_r} \tag{20.14}
```

(yuvarlama dışında). Yanlış bir datumun ne yaptığını da (20.8) söyler: Kanal numarasıyla doğrusal değişen, eğimi $M\lambda_0\delta$ olan bir terim doğurur.
$M\approx B/\lambda_0$ yazılınca dalga boyu sadeleşir:

```math
\gamma = B\,\delta = 3.511\times10^{-4}\,B \tag{20.15}
```

Demek ki alıcı kanalları farklı geciktirmez. Fazı koda göre, bütün uydularda aynı süre kadar geciktirir. Eğim, çevrimleri koddan
okuduğumuz bir başlangıç noktasından saydığımız için ortaya çıkar. $B=72$ m olan, yani 0.24 mikrosaniye kayıklığı olan bir alıcı kanal başına
25 mm'lik bir eğim doğurur ve bu eğim G1 ile G2'de aynıdır. Çevrim cinsinden datumun kayıklığı $M=72/0.1871=385$ olur.

Bu, sonuçlarda karşımıza çıkacak bir ayrıntıyı da açıklar: Aynı eğimin iki kestirimi kanal başına milimetrenin onda birkaçından bir milimetreye kadar
farklı olabilir. Datumun alındığı kodun birkaç metrelik hatası vardır (GLONASS kodunun kendi frekanslar arası bias'ları vardır) ve her çevrim
eğimi 0.066 mm değiştirir.

3.02 sürümünden beri gözlem dosyaları bu kayıklığı `GLONASS COD/PHS/BIS` başlık kaydında verebilir ([Romero, 2020][romero-2020], 5.2.16 kısmı). Formatın kuralına göre dosya yazılmadan önce fazlar
bu kayıklık için düzeltilmiş olmalıdır; kayıt bunu yalnızca belgeler. İncelediğimiz dosyalarda ise kayıklık
hâlâ fazların içindeydi. Bu durumda iki alıcı arasındaki eğim, onların $B_{\mathrm{hdr}}$ değerlerinden
şöyle öngörülür:

```math
\gamma = -\delta\,(B_{\mathrm{hdr,rover}}-B_{\mathrm{hdr,base}}) \tag{20.16}
```

Başlık kod eksi faz değerini verir, eksi işareti bundan gelir. Denemelerimizde bu değerler üç markada doğruydu, dördüncüsünde ise kanal başına 6 mm
yanlıştı (20.7 kısmı). Demek ki bu öngörü, verinin doğrulaması gereken bir ilk tahmindir. Öngörü yoksa eğim yalnızca
veriden bulunmalıdır.

![Kanal numaraları arasındaki farka göre bir ikili farkın hatası](figures/ch20-linear-errors.svg)

*GLONASS tam sayılarını bozan her şey, kanal numaraları arasındaki farkla doğrusal değişir. Beş çevrim yanlış bir datum zararsızdır. Kanal başına
6 mm'lik bir eğim bile frekansları birbirinden uzak uyduları bozar; kanal başına 24 mm ise neredeyse hepsini bozar. (G1 için hesaplandı.)*

## 20.5 Eğim veriden nasıl bulunur

Konumun, saat farkının ve atmosferin birkaç milimetreye kadar bilindiğini varsayıyoruz. Bu noktaya nasıl gelindiğini bir sonraki kısımda göreceğiz. O zaman datum tam sayısı
çıkarılmış ikili farklar şöyledir:

```math
a_i(\gamma) = \frac{x_i-x_r-\gamma(k_i-k_r)+\lambda_rn_r}{\lambda_i} \tag{20.17}
```

$\gamma$ doğruysa bütün $a_i$ değerleri, gürültü dışında, tam sayıdır. Yanlışsa kesirli kısımları dağılır. Bu yüzden değerlerin tam sayılardan ne kadar uzak olduğunu
ölçüyoruz:

```math
J(\gamma) = \frac1m\sum_{i=1}^{m}\bigl(a_i(\gamma)-\mathrm{round}\,a_i(\gamma)\bigr)^2 \tag{20.18}
```

Aradığımız, $J$ değerini en küçük yapan $\gamma$ değeridir. $J$ bir parabol değildir: Yuvarlama birçok yerel minimum doğurur. Bu yüzden iterasyon yapmıyor, ince bir griddeki
bütün değerleri deniyoruz. Tek bir bilinmeyen olduğu için bunun hesap yükü azdır.

Aramanın nasıl yapılacağını $J$ fonksiyonunun dört özelliği belirler.

**1. Yanlış bir eğimde $J$ ne kadar büyüktür?** O zaman kesirli kısımlar $-0.5$ ile $+0.5$ arasına düzgün dağılmıştır. Böyle bir sayının karesinin ortalaması şudur:

```math
\int_{-0.5}^{0.5}u^2\,du = \frac1{12} \tag{20.19}
```

Tam sayılardan RMS uzaklık $1/\sqrt{12}=0.29$ çevrim olur. Doğru eğimde ise gürültü kadardır, belki 0.02 çevrim. 0.29 dolayında bir RMS "hiçbir şey bulunamadı" demektir.

**2. Grid ne kadar geniş olmalıdır?** $\gamma$ değerini $\lambda_0$ kadar artıralım. O zaman $a_i$ neredeyse tam $k_i-k_r$ kadar, yani bir tam sayı kadar değişir ve $J$ aynı kalır: Bu, (20.12)'nin $n=1$ durumudur. Dolayısıyla $J$ fonksiyonunun
bütün farklı değerleri bir dalga boyu genişliğindeki bir aralıktadır; bu aralık G1'de kanal başına $-9.4$ ile $+9.4$ cm arasıdır.

**3. Grid ne kadar sık olmalıdır?** Referansa en uzak uydu 13 kanal ötededir; $\gamma$ değeri
$\lambda_0/(2\times13)=7$ mm yanlış olunca bu uyduda hata yarım çevrime ulaşır. Minimumun genişliği birkaç milimetredir. 0.2 mm'lik bir adım fazlasıyla yeter.

**4. En küçük değer yanlış olan olabilir mi?** Evet. Dört uydu üç tane $a_i$ değeri verir ve bin deneme eğimi arasında, üç sayıyı rastlantıyla tam sayılara yaklaştıran bir tanesi
kolayca bulunur. Bu tehlikenin ölçüsü olarak *kontrastı* kullanıyoruz: minimumun yakın çevresi dışındaki en küçük $J$ değerinin minimuma
bölümü. 1'e yakın bir kontrast, iki eğimin veriyi aynı derecede iyi açıkladığı anlamına gelir.

Aşağıdaki simülasyon bunu gösteriyor. Gerçek eğim kanal başına $-24.3$ mm'dir. Fazlarda iki tür hata vardır: her epokta yenilenen 3 mm'lik gürültü ve
her uydu için sabit kalan 8 mm'lik bir hata. İyonosferden veya multipath'ten geriye kalanlar da birkaç dakika boyunca böyle sabit kalır.

```python
import numpy as np

c = 299792458.0
delta = 1 / 2848                                  # relative step per channel
wavelength = lambda k: c / (1602e6 * (1 + np.asarray(k) * delta))

grid = np.arange(-0.0936, 0.0936, 0.0002)         # trial rates [m per channel]

def scan(a0, dk, lam):
    """J of (20.18) for all trial rates; a0: double differences [cycles] at rate zero."""
    a = a0 - grid[:, None] * dk / lam
    return np.mean((a - np.round(a)) ** 2, axis=1)

def result(J, neighbourhood=0.004):
    """Best rate, RMS distance from integers, contrast."""
    i = np.argmin(J)
    second = J[np.abs(grid - grid[i]) > neighbourhood].min()
    return grid[i], np.sqrt(J[i]), second / J[i]

def simulate(rng, k, epochs, rate=-0.0243, noise=0.003, constant=0.008):
    """Mean of J over the epochs; the first satellite is the reference."""
    k = np.asarray(k)
    lam = wavelength(k)
    N = rng.integers(-1000, 1000, k.size)
    datum = N[0] + 3                              # wrong by three cycles
    arc = lam * N + rate * k + 159.0 + rng.normal(0, constant, k.size)
    J = 0.0
    for _ in range(epochs):
        x = arc + rng.normal(0, noise, k.size)
        a0 = (x[1:] - x[0] + lam[0] * datum) / lam[1:]
        J = J + scan(a0, k[1:] - k[0], lam[1:]) / epochs
    return result(J)

few, many = [1, -4, 5, 6], [1, -4, 5, 6, -7, 0, 4, -3, 2]
for k, epochs in ((few, 1), (few, 20), (few, 100), (many, 20)):
    rng = np.random.default_rng(20)
    rates = np.array([simulate(rng, k, epochs)[0] for _ in range(200)])
    wrong = np.sum(np.abs(rates + 0.0243) > 0.002)
    print(f"{len(k)} satellites, {epochs:3d} epochs: more than 2 mm per channel wrong in {wrong:2d} of 200 cases")
```

```text
4 satellites,   1 epochs: more than 2 mm per channel wrong in 43 of 200 cases
4 satellites,  20 epochs: more than 2 mm per channel wrong in 42 of 200 cases
4 satellites, 100 epochs: more than 2 mm per channel wrong in 33 of 200 cases
9 satellites,  20 epochs: more than 2 mm per channel wrong in  1 of 200 cases
```

Dört uyduyla arama, ne kadar uzun gözlem yaparsak yapalım, her beş durumdan birinde yanlış sonuç verir. Tam sayılar ve sabit hatalar, arklar sürdükçe aynı
kalır. Bir epokta rastlantıyla uyan bir kombinasyon sonraki epokta da uyar. Daha çok epok gürültüyü azaltır, ama yanlış minimumları yalnızca başka kanallardaki
daha çok uydu ortadan kaldırır.

Bu yüzden bir eğimi kabul etmek için akla yatkın bir kural üç parçadan oluşur: yeterli veri (örneğin 5 dakikaya yayılmış 20 epok), küçük bir RMS (0.12 çevrimin altında)
ve belirgin bir minimum (en az 2.5 kontrast). (20.16) gibi bir öngörü varsa çok daha azı yeter. O zaman ikili farkların öngörülen eğimde tam sayılara
yakın olduğunu ve aramanın bulduğu en iyi eğimin kanal başına 3 mm içinde kaldığını denetlemek yeterlidir. Bunun için üç epok yeter, çünkü soru artık
"bin eğimden hangisi?" değil, yalnızca "bu mu?" sorusudur.

Tam sayılar bilinince, milimetrenin son onda birleri bir doğrudan bulunur. (20.13)'e göre $x_i-\lambda_iN_i$ değerleri $k_i$ değerlerine karşı çizilirse, kesim noktası $d$ ve
eğimi $\gamma$ olan bir doğru verir. Noktaları eşit doğrulukta olan bir doğruda ([4. bölüm](04-least-squares.md)) eğimin standart sapması şudur:

```math
\sigma_\gamma=\frac{\sigma_x}{\sqrt{\sum_i(k_i-\bar k)^2}} \tag{20.20}
```

$\sigma_x=2$ mm ve örnekteki dokuz kanal için ($\sum(k_i-\bar k)^2 = 156-16/9 = 154.2$) bu, kanal başına 0.16 mm eder.

### İki gerçek alıcı

Şimdi gerçek veriye geçiyoruz: Wettzell'de aynı antene bağlı, farklı marka iki alıcı. Böyle bir *sıfır bazda* (zero baseline) geometri, atmosfer ve
multipath bile iki alıcıda aynıdır ve tekli farkta birbirini götürür. Geriye yalnızca (20.13) denklemi kalır.

```python
from pygnsslab import io
from pygnsslab.positioning.glonass import channel_table

rover = io.read_rinex_obs("tests/data/WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz")
base = io.read_rinex_obs("tests/data/WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz")
channel = channel_table(rover, base, io.read_rinex_nav("tests/data/BRDC00IGS_R_20262850400_04H_GR.rnx.gz"))
sats = [str(s) for s in rover.systems["R"].sats]
assert sats == [str(s) for s in base.systems["R"].sats]

k = np.array([channel[s] for s in sats])
lam = wavelength(k)
x = (rover.grid("R", "L1C") - base.grid("R", "L1C")) * lam          # phase, rover minus base [m]
d_code = rover.grid("R", "C1C") - base.grid("R", "C1C")             # code, rover minus base [m]

dd = x - x[:, [0]]                                                  # double differences against the first satellite
jump = np.nanmax(np.abs(np.diff(dd, axis=0)), axis=0)
use = (np.isfinite(dd).sum(axis=0) > 60) & (jump < 0.05)            # long arcs without a cycle slip
print("satellites", [s for s, u in zip(sats, use) if u])
print("channels  ", k[use])

datum = np.round(np.nanmean(x[:, 0] - d_code[:, 0]) / lam[0])
others = use & (np.arange(k.size) > 0)
dk = k[others] - k[0]

def estimate(datum):
    a0 = (np.nanmean(dd[:, others], axis=0) + lam[0] * datum) / lam[others]
    rate, rms, contrast = result(scan(a0, dk, lam[others]))
    n = np.round(a0 - rate * dk / lam[others])                      # integers, then the straight line
    fit = np.polyfit(k[use], np.append(0.0, (a0 - n) * lam[others]), 1)[0]
    return a0, rate, rms, contrast, fit

a0, rate, rms, contrast, fit = estimate(datum)
print("fractional parts at rate 0:", np.round(a0 - np.round(a0), 2))
print(f"scan: {1e3 * rate:.1f} mm per channel, RMS {rms:.3f} cycles, contrast {contrast:.0f}")
print(f"straight line: {1e3 * fit:.2f} mm per channel, predicted by the headers: {-1e3 * delta * (0.0 + 71.94):.2f}")
for shift in (10, 384):
    print(f"datum {shift:3d} cycles larger: {1e3 * estimate(datum + shift)[4]:.2f} mm per channel")
```

```text
satellites ['R01', 'R02', 'R08', 'R10', 'R11', 'R17', 'R18', 'R24']
channels   [ 1 -4  6 -7  0  4 -3  2]
fractional parts at rate 0: [-0.34  0.36  0.06  0.13 -0.38 -0.47 -0.13]
scan: -24.6 mm per channel, RMS 0.011 cycles, contrast 82
straight line: -24.48 mm per channel, predicted by the headers: -25.26
datum  10 cycles larger: -23.83 mm per channel
datum 384 cycles larger: 0.76 mm per channel
```

Sıfır eğimde ikili farklar rastgele sayılara benziyor. Tek bir eğimde ise hepsi tam sayılara 0.03 çevrimden daha yakın. Başka hiçbir eğim
bunun yanına yaklaşmıyor.

Son iki satır, bias için yaptığımız açıklamayı sınıyor. Base alıcısının başlığı, kod ile faz arasındaki kayıklık için $-71.94$ m bildiriyor. (20.14)'e göre bu,
datumda 384 çevrime karşılık gelir. Bunları ekleyince eğim, bir milimetreden küçük bir kalan dışında yok oluyor. Alıcılar kanallara farklı davranmıyor. Yalnızca saymaya
farklı yerlerden başlıyorlar.

![Bir sıfır bazın çevrim cinsinden ikili farkları, bias düzeltmesinden önce ve sonra](figures/ch20-fractions.svg)

*Sıfır bazın yedi ikili farkı (ölçülmüş, bir saat). Solda: bias eğimi hesaba katılmadan en yakın tam sayıya uzaklık. Sağda: aynısı, aramanın bulduğu
eğimle.*

![Frekanslar arası bias eğimi aramasının maliyet fonksiyonu](figures/ch20-scan.svg)

*Aynı veri için, bütün deneme eğimlerinde tam sayılardan RMS uzaklık. Bütün uydularla tek bir derin minimum vardır. Yalnızca dört uyduyla (kesikli) kanal başına $+48$ ve $+90$ mm'de başka minimumlar ortaya çıkar. Bu sıfır
bazda doğru olan yine de daha derindir, ama bir santimetrelik hatalar onları eşitleyebilirdi. Gri çizgi, rastgele sayıların değeri olan 0.29 çevrimi gösterir.*

## 20.6 Adımların sırası

Arama, çevrimin küçük bir kesrine kadar bilinen GLONASS ambiguity'leri gerektirir. Oturumun başında bunlar ancak birkaç desimetreye kadar bilinir. Gereken
hassasiyet nereden gelir? Öteki uydu sistemlerinden.

**1. adım: GPS, Galileo ve BeiDou'yu çözmek.** Bunun için 18. bölümdeki yöntemler kullanılır. Bu sistemlerde iki sorunun ikisi de yoktur.

**2. adım: Çözümü bu tam sayılara koşullamak.** Artık konum, saatler ve atmosfer milimetreler veya santimetreler düzeyinde bilinir; onlarla birlikte, tam sayıları hâlâ bilinmese de, GLONASS
ambiguity'leri de bilinir. 17. bölümde konum için bu formülü, (17.6) ve (17.7)'yi, türetmiştik. Formül başka bilinmeyenler için de aynen geçerlidir. Çözülmüş ambiguity'ler $\check{\mathbf a}_1$ verildiğinde, henüz çözülmemiş
$\hat{\mathbf a}_2$ ambiguity'leri için şöyledir:

```math
\hat{\mathbf a}_{2|1}=\hat{\mathbf a}_2-\mathbf Q_{21}\mathbf Q_{11}^{-1}(\hat{\mathbf a}_1-\check{\mathbf a}_1),\qquad
\mathbf Q_{2|1}=\mathbf Q_{22}-\mathbf Q_{21}\mathbf Q_{11}^{-1}\mathbf Q_{12} \tag{20.21}
```

**3. adım: Eğimi bulmak veya doğrulamak.** Bu, artık 2 cm veya daha iyi bilinen ambiguity'lerden, her bant ve her izleme modu çifti için ayrı ayrı yapılır.

**4. adım: Hepsini birlikte çözmek.** Bütün sistemlerin ambiguity'leri tek bir tam sayı aramasına girer. Aramadan önce bilinen kayıklıklar, yani

```math
o_i=\gamma(k_i-k_r)-\lambda_rn_r+\lambda_in_i^0 \tag{20.22}
```

değerleri $x_i-x_r$ farklarından çıkarılır ve sonuç $\lambda_i$ ile bölünür. $n_i^0$ tam sayıları yalnızca sayıları küçültmeye yarar; hangi değer seçilse olur.

**5. adım: Karşılaştırmak.** Bulunan konum, 2. adımın konumuyla karşılaştırılır.

Son adım bir güvenlik ağıdır. Eğim yanlış olsaydı GLONASS yanlış tam sayılara sabitlenir ve konumu yana çekerdi. Fark ne kadar büyük olabilir? $\mathbf x_1$, kovaryans
matrisi $\mathbf Q_1$ olan GLONASS'sız çözüm; $\mathbf x_2$ ise aynı verilere ek veriler de katan çözüm olsun. Bize farkın kovaryans matrisi
gerekiyor. Normal denklemlerin birleştirilmesinde (4. bölüm) ikinci çözüm şöyledir:

```math
\mathbf x_2=\mathbf Q_2(\mathbf Q_1^{-1}\mathbf x_1+\mathbf A^\top\mathbf W\mathbf y)
```

Buradaki yeni $\mathbf y$ ölçüleri $\mathbf x_1$ çözümünden bağımsızdır. Bu yüzden $\mathbf x_2$ ile $\mathbf x_1$ arasındaki kovaryans $\mathbf Q_2\mathbf Q_1^{-1}\mathbf Q_1=\mathbf Q_2$ olur ve şu sonuç çıkar:

```math
\mathrm{Cov}(\mathbf x_1-\mathbf x_2)=\mathbf Q_1+\mathbf Q_2-2\mathbf Q_2=\mathbf Q_1-\mathbf Q_2 \tag{20.23}
```

Dikkat çekici bir sonuç: Bir çözüm ile aynı çözümün daha çok veriyle yapılmışı arasındaki farkın varyansı, ilk çözümün kendi varyansından *küçüktür*. Testte $\mathbf Q_1-\mathbf Q_2$
yerine $\mathbf Q_1$ kullanırsak cömert davranmış oluruz; bu, formal matrislerin içermediği hatalara pay bırakır. Kurala göre GLONASS şu koşulda kabul edilir:

```math
(\mathbf x_1-\mathbf x_2)^\top\mathbf Q_1^{-1}(\mathbf x_1-\mathbf x_2)\le 4^2 \tag{20.24}
```

Normal dağılımlı hatalarda sol taraf, durumların %0.1'inde veya daha azında 16'yı aşar (üç serbestlik dereceli ki-kare dağılımı,
[ek A](appendix-a-mathematics.md)).

Öteki sistemler çözülemiyorsa, örneğin binalar gökyüzünün büyük kısmını kapatıyorsa, ama eğim zaten biliniyorsa 4. adım tek başına yapılabilir. GLONASS en çok burada işe yarar.

## 20.7 Neler ölçüldü

Aşağıdaki sayılar, Avrupa'daki sabit istasyonlar arasındaki on iki sıfır bazda ve kısa bazda, kinematik modda, her biri altı saatlik dört
oturumla pygnsslab kullanılarak ölçüldü.

**Eğimler.** Öteki markaların, bir markaya (A) göre eğimleri aşağıdadır. Değişik yerlerde aynı çıktılar: A'dan C'ye, C'den D'ye, D'den A'ya giden lup kanal başına 0.3 mm içinde
kapandı.

| alıcılar | A'ya göre eğim, G1 | başlıkların öngördüğü |
|---|---:|---:|
| A markası | 0 | 0 |
| B markası | kanal başına $-0.8$ mm | 0 |
| C markası | kanal başına $+24.0$ mm | $+25.3$ |
| D markası | kanal başına $-5.9$ mm | 0 veya değer yok |

D için öngörü kanal başına 6 mm yanlıştır. Aralarında sekiz kanal olan iki uyduda bu 48 mm eder, yani dalga boyunun dörtte biri. Burada başlığa güvenen ya tam sayıları
bulamaz ya da yanlışlarını bulur. Aynı nedenle, markalar farklıyken eğimin sıfır olduğu da varsayılmamalıdır. Bu varsayımla yapılan bir denemede (20.24) karşılaştırması GLONASS'ı epokların yaklaşık
yarısında reddetti. Hiçbir yanlış çözüm geçemedi, ama bir şey de kazanılmadı.

**Kazanç.** Gökyüzü açıkken bu kadar kısa bazlarda tek başına GPS yeter. Kazanç, binaların arasında olduğu gibi yalnızca 30° üzerindeki uydular kullanılınca ortaya çıkar. Yaklaşık 34 500 epok
içinde "fixed" olduğu halde 5 cm'den fazla yanlış olan epoklar:

| uydu sistemleri | fixed epoklar | yanlış olanlar |
|---|---:|---:|
| GPS | %97.6 | 588 |
| GPS + GLONASS | %99.6 | 33 |
| GPS + Galileo | %99.9 | 36 |
| GPS + Galileo + GLONASS | %100.0 | 0 |

Daha çok uydu, yanlış tam sayıları görünür kılar. Bu bölümdeki emeğin en iyi gerekçesi budur.

**Kararlılık.** Bir alıcı çiftinin eğimi bir gün, hatta iki buçuk yıl boyunca kanal başına yarım milimetre içinde aynı kaldı. Hep aynı alıcı çiftini kullanan biri eğimi bir kez belirleyip
ondan sonra GLONASS'ı ilk epoktan başlayarak kullanabilir.

## 20.8 GLONASS kodu

Kod ölçülerinde de frekanslar arası bias'lar vardır ve bunlar fazdakiler kadar düzenli değildir ([Geng ve Bock, 2016][geng-bock-2016]; [Kouba, 2015][kouba-2015]). Bunları yukarıdaki sıfır bazda görebilirsiniz:
`np.nanmean(d_code, axis=0)` değerini yazdırın; $-7$ kanalındaki 160.3 m'den $+6$ kanalındaki 157.6 m'ye, kanal başına yaklaşık 0.2 m azalan değerler bulacaksınız. Başka markalar arasında metrelere ulaşırlar.

Tek bir bilinmeyenle saatten ve konumdan ayrılamazlar; "$k$ ile doğrusal" modeli de her zaman iyi değildir. Alışılmış çare gösterişsizdir: GLONASS koduna daha
küçük bir ağırlık, örneğin GPS'inkinin üç katı bir standart sapma verilir ([Kouba, 2015][kouba-2015], 3. kısım). Zaten birkaç dakika sonra çözümde faz ağır basar ([15. bölüm](15-precise-point-positioning.md)).

## 20.9 PPP'de GLONASS tam sayıları

PPP'de base alıcısı yoktur ve uyduların faz bias'ları birbirini götürmez. 19. bölüm çıkış yolunu gösterdi: Bir analiz merkezi bu bias'ları kestirir
ve saatlerle birlikte yayımlar. GPS, Galileo ve BeiDou için bu yapılıyor ([Geng vd., 2022a][geng-2022a]). GLONASS için bunu yapan bir merkez bulamadık. Ama bias'lar, koordinatları bilinen istasyonlardan oluşan bir ağla
kestirilebilir ([Ge vd., 2008][ge-2008]; [Geng ve Bock, 2016][geng-bock-2016]). İlkesini gösteriyoruz, çünkü bu bölümün bütün düşünceleri burada bir kez daha bir araya geliyor.

**Denklemler.** 19. bölümdeki (19.5) denkleminde olduğu gibi, ionosphere-free ambiguity bir wide-lane ve bir narrow-lane kısmına ayrılır. $N_{WL}=N_1-N_2$ ile:

```math
A_{IF}=\frac{f_1^2\lambda_1N_1-f_2^2\lambda_2N_2}{f_1^2-f_2^2}
=\frac{c\,(f_1N_1-f_2N_2)}{f_1^2-f_2^2}
=\lambda_{NL}N_1+\beta_{WL} N_{WL},\qquad \lambda_{NL}=\frac{c}{f_1+f_2},\quad \beta_{WL}=\frac{c\,f_2}{f_1^2-f_2^2} \tag{20.25}
```

Narrow-lane dalga boyu $\lambda_{NL}$ 10.5 cm'dir. Her $r$ istasyonu her $s$ uydusu için iki değer verir: Melbourne-Wübbena kombinasyonunun ([Melbourne, 1985][melbourne-1985]; [Wübbena, 1985][wubbena-1985]) ortalaması $M_r^s$ ve
GPS ile Galileo'nun zaten çözülmüş olduğu bir PPP çözümünün ionosphere-free ambiguity'si $A_r^s$. Uydu ve alıcı bias'larıyla bunlar şöyledir:

```math
\begin{aligned}
M_r^s &= N_{WL} + w^s + w_r + c_r\,k^s\\
\frac{A_r^s-\beta_{WL} N_{WL}}{\lambda_{NL}} &= N_1 + d^s(t) + o_r + \frac{\gamma_r k^s}{\lambda_{NL}}
\end{aligned} \tag{20.26}
```

$w^s$ ve $d^s$, aradığımız uydu bias'larıdır. $w_r$ ve $o_r$ alıcının bias'larıdır; $c_r$ (kanal başına çevrim) ve $\gamma_r$ (kanal başına metre) ise alıcının wide-lane ve narrow-lane'deki
frekanslar arası bias eğimleridir.

**Çözüm.** (20.26)'da tam sayıları kimse bilmez. Ama aynı uyduyu birçok istasyon görüyorsa, alıcı bias'ları çıkarıldıktan sonra değerlerinin *kesirli kısımları* uyuşmak zorundadır. Birinci denklem
dönüşümlü çözülür: Uydu bias'ları verilmişken her alıcının eğimi ve sabit kayıklığı 20.5 kısmındaki gibi bir aramayla bulunur; alıcı bias'ları verilmişken her uydunun
ortalama kesirli kısmı alınır; bu yinelenir. Kesirli kısımların ortalaması bir çember üzerinde alınmalıdır, çünkü 0.49 ile $-0.49$ komşudur: $\cos 2\pi u$ ve $\sin 2\pi u$ değerlerinin ortalaması alınır ve
yeniden açıya çevrilir. Wide-lane tam sayıları bilinince ikinci denklem en küçük karelerle çözülür; bu çözüm, en yakın tam sayılara yuvarlamayla dönüşümlü olarak yinelenir.

**Belirlenemeyenler.** Bir sabit, bütün $w^s$ değerlerinden bütün $w_r$ değerlerine taşınabilir. Kanal numarasıyla doğrusal değişen bir kısım $w^s$ teriminden $c_rk^s$ terimine taşınabilir. Bir tam sayı da $w^s$ teriminden $N_{WL}$ terimine taşınabilir. Bunlar yine
20.3 kısmındaki serbest yönlerdir. Bir anlaşmayla sabitlenirler, örneğin bias'ları küçük olan bir alıcı grubunun ortalama eğimi sıfır alınır. Bias'ları sonradan kullanan kişi kendi alıcı bias'larını kestirir,
bunlar da anlaşmayı soğurur.

**Yerinde durmayan hedef.** GPS'te bir uydunun narrow-lane bias'ı, analiz merkezi saatlerini çözülmüş tam sayılarla hesaplıyorsa, bir gün boyunca neredeyse sabittir ([19. bölüm](19-ppp-ar.md)). GLONASS'ta sabit değildir. Nedeni saatlerdir: Analiz merkezleri GLONASS saatlerini
gerçel değerli ambiguity'lerle kestirir; bu yüzden bu saatler bir tam sayı saatine bağlı değildir ve ona göre saatte çevrimin yüzde birkaçı kadar kayar. Dolayısıyla $d^s$ zamanın bir fonksiyonu olmalıdır; burada
her saatte bir köşesi olan kırık bir çizgi kullanılır. Gün başına tek bir sabitle residual'ların RMS değeri 0.16 ile 0.17 çevrim arasındaydı, kırık çizgiyle 0.05 ile 0.07 arasına indi.

**İşe yarıyor mu, değiyor mu?** pygnsslab ile, 56 istasyonluk bir ağ ve kullanıcı olarak 14 başka istasyonla ölçüldü:

* İşe yarıyor. 24 saatlik statik modda üç markanın alıcılarında GLONASS, epokların %92 ile %99'u arasında çözüldü; narrow-lane eğimleri 20.7 kısmındakilerle uyuştu. Başka iki markanın alıcıları çoğunlukla başarısız oldu, çünkü wide-lane
  bias'ları kanal numarasıyla doğrusal değişmiyor. (20.26) modeli onlara uymuyor.
* Kazanç getirmedi. Üç saatlik kinematik oturumlarda fixed epokların oranı, ilk fixed çözüme kadar geçen süre ve doğruluk, gerçel değerli GLONASS ambiguity'leriyle elde edilenlerle aynıydı.

İkinci sonuç açıklanmayı hak ediyor, çünkü tipiktir. Tam sayılar, ambiguity'ler kötü bilindiği sürece, yani oturumun başında yardımcı olur. Ama başlangıçta GLONASS henüz çözülemez, çünkü önce
alıcının kendi eğimleri bulunmalıdır, bu da GPS ve Galileo'nun zaten çözülmüş olmasını gerektirir. O ana gelindiğinde konum bir santimetre doğruluğundadır ve başka ambiguity'leri çözmek, artık var olmayan bir
belirsizliği gidermeye çalışmak olur. PPP'de GLONASS'ın kazancı *ölçülerinden* gelir. Ölçüler gerçel değerli çözümü ilk epoktan başlayarak güçlendirir ve GPS ile Galileo daha erken
çözülür: İlk fixed çözüme kadar geçen sürenin medyanı yalnız GPS'le 24 dakika, GPS ve gerçel değerli GLONASS'la 18.5 dakikaydı.

## 20.10 BeiDou: iki kuşak, üç tür yörünge

BeiDou iki uydu kuşağından oluşur. Kullanıcı için bunlar neredeyse iki ayrı sistemdir.

* **BeiDou-2**, başlıca 2007 ile 2012 arasında Asya için kuruldu ([Teunissen ve Montenbruck, 2017][teunissen-montenbruck-2017], 10. bölüm); uyduları yer sabit (GEO), eğik yer eşzamanlı (IGSO) ve orta (MEO) yörüngelerdedir. Yenilemelerden sonra 5 GEO, 7 IGSO ve 3 MEO uydusu vardır.
* 2017'den beri fırlatılan **BeiDou-3** bütün dünyaya hizmet verir. Başlıca orta yörüngelerdeki yaklaşık 24 uydudan oluşur, öteki iki türün her birinden de üçer uydusu vardır ([BeiDou ICD][beidou-icd]).

İkisi de B1I ve B3I sinyallerini yayar ([BeiDou ICD][beidou-icd]), bu yüzden bir alıcı onları birlikte kullanabilir.

**Yörüngeler.** Kepler'in üçüncü yasası ([7. bölüm](07-orbits.md)), $a=\sqrt[3]{GM(T/2\pi)^2}$, $T$ periyodu için yarıçapı verir. Bir yıldız günü, yani 23 h 56 min için yarıçap 42 164 km'dir. Ekvatorun üzerinde böyle bir yörüngedeki uydu
gökyüzünde hareketsiz durur (GEO). Yörünge eğikse uydu yer üzerinde sekiz biçiminde bir iz çizer (IGSO). Bir MEO uydusunun turu 12 h 53 min sürer, yörüngesinin yarıçapı
27 900 km'dir.

Hareketsiz duran bir uydunun hassas konum belirlemede iki sakıncası vardır. Geometrisi değişmediği için ambiguity'si ile konum birbirinden yavaş ayrılır; istasyondaki multipath da
sabittir ve ortalama almakla kaybolmaz. Analiz merkezleri de aynı güçlüğü yaşar: Uydu ile istasyonları arasındaki geometri neredeyse hiç değişmez, bu yüzden en düşük doğruluklu yörünge ve saatler
GEO uydularınınkilerdir; [Steigenberger vd. (2013)][steigenberger-2013] bunlar için birkaç desimetre, IGSO uyduları için bir ile iki desimetre buldu. Çoğu zaman bunları dışarıda bırakmak daha iyidir. Görünen uydu çok azsa her uydu işe yarar.

### Yükseklik açısına bağlı kod

IGSO ve MEO yörüngelerindeki BeiDou-2 uydularının kod ölçüleri, uydunun yükseklik açısına bağlı bir hata içerir. Bu hata uydunun kendisinde, büyük olasılıkla uydu gövdesindeki yansımalardan
doğar ve bütün alıcılarda aynıdır. [Wanninger ve Beer (2015)][wanninger-beer-2015] onu çok sayıda istasyondan belirledi. Bunun için geometrinin yok olduğu kod eksi faz farkını, ikinci bir frekansla
iyonosferden arındırılmış olarak kullandılar ([8. bölüm](08-observation-equations.md)). Her on derecede bir düzeltme verirler; düzeltmeler koda *eklenir*:

| yükseklik açısı | 0° | 10° | 20° | 30° | 40° | 50° | 60° | 70° | 80° | 90° |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IGSO, B1I [m] | $-0.55$ | $-0.40$ | $-0.34$ | $-0.23$ | $-0.15$ | $-0.04$ | 0.09 | 0.19 | 0.27 | 0.35 |
| IGSO, B3I [m] | $-0.27$ | $-0.23$ | $-0.21$ | $-0.15$ | $-0.11$ | $-0.04$ | 0.05 | 0.14 | 0.19 | 0.32 |
| MEO, B1I [m] | $-0.47$ | $-0.38$ | $-0.32$ | $-0.23$ | $-0.11$ | 0.06 | 0.34 | 0.69 | 0.97 | 1.05 |
| MEO, B3I [m] | $-0.22$ | $-0.15$ | $-0.13$ | $-0.10$ | $-0.04$ | 0.05 | 0.14 | 0.27 | 0.36 | 0.47 |

Bu noktaların arasında doğrusal enterpolasyon yapılır. (B2I'nın kendi satırı vardır, burada verilmemiştir.) GEO uyduları kapsam dışıdır. Yükseklik açıları değişmediği için bu etki öteki sabit hatalardan ayrılamaz.

İki frekanslı bir kombinasyonda hata büyür. B1I ve B3I'nın ionosphere-free kombinasyonunun katsayıları $+2.944$ ve $-1.944$ değerleridir:

```python
from pygnsslab.models.beidou import code_variation_correction as variation

f1, f3 = 1561.098e6, 1268.52e6
a = f1 ** 2 / (f1 ** 2 - f3 ** 2)
wide_lane = c / (f1 - f3)
el = np.radians([0, 10, 30, 50, 70, 90])
b1, b3 = variation("M", "2", el), variation("M", "6", el)
print("B1I               [m]", np.round(b1, 2))
print("ionosphere-free   [m]", np.round(a * b1 + (1 - a) * b3, 2))
print("wide lane    [cycles]", np.round((f1 * b1 + f3 * b3) / (f1 + f3) / wide_lane, 2))

at = lambda lo, hi: np.mean([a * variation("M", "2", e) + (1 - a) * variation("M", "6", e) for e in np.radians(np.linspace(lo, hi, 31))])
print(f"from 10-25 to 70-85 degrees: {at(70, 85) - at(10, 25):.2f} m")
```

```text
B1I               [m] [-0.47 -0.38 -0.23  0.06  0.69  1.05]
ionosphere-free   [m] [-0.96 -0.83 -0.48  0.08  1.51  2.18]
wide lane    [cycles] [-0.35 -0.27 -0.17  0.05  0.49  0.77]
from 10-25 to 70-85 degrees: 2.66 m
```

Ufuktan zenite kadar bir MEO uydusunun ionosphere-free kodu 3.1 m değişir. Veri bunu doğruluyor: Bir istasyonda BeiDou-2 MEO uydularının ortalama residual'ı 10° ile 25° arasında $+1.07$ m,
70° ile 85° arasında $-1.86$ m idi; değişim 2.93 m'dir, model ise 2.66 m diyor. (İşaretler terstir, çünkü residual'lar hatayı, tablo ise hatanın düzeltmesini içerir.) Koddan türetilen wide-lane, bir tam çevrimden
fazla değişir. Onun ortalamasını düzeltme yapmadan uzun bir ark boyunca alan, yanlış bir tam sayı bulur ([Guo vd., 2016][guo-2016]).

![BeiDou-2 kod değişimlerinin yükseklik açısına bağlılığı](figures/ch20-beidou-code.svg)

*[Wanninger ve Beer (2015)][wanninger-beer-2015] çalışmasına göre, orta yörüngedeki BeiDou-2 uydularının kod düzeltmeleri ve bunların B1I ile B3I'nın ionosphere-free kombinasyonunda aldığı değerler.*

### Sıfırı farklı olan saatler

Uydu saatleri her zaman bir anlaşmaya, *kod datumuna* göre verilir: Saat, belirli bir kod sinyali kombinasyonuna uyan saattir ([Schaer, 2018][schaer-2018], 6.3.3 kısmı). Tek bir uydu sisteminde anlaşmadaki ortak bir hatanın zararı yoktur. Hata
bütün uydularda aynıdır ve alıcı saatinin içinde kaybolur.

Bir analiz merkezinin ürünlerinde BeiDou-2 ile BeiDou-3 saatlerinin datumu aynı değildir. Aralarında 15 m, yani 50 ns fark bulduk. Bütün BeiDou uyduları için tek bir alıcı saati kestirilirse bu
sabit kaybolamaz. $\mathbf e_2$, her BeiDou-2 ölçüsü için bir, bütün ötekiler için sıfır içeren vektör olsun. Bir $b$ kayıklığı ölçüleri $b\mathbf e_2$ kadar, en küçük kareler çözümünü ise şu kadar bozar:

```math
\delta\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\,\mathbf e_2\,b \tag{20.27}
```

Bu ancak $\mathbf e_2$, $\mathbf A$ matrisinin bütün sütunlarına dikse sıfırdır, bu da hiçbir zaman olmaz. Ama BeiDou-2'ye kendi bilinmeyenini, yani bir *sistemler arası bias* (inter-system bias) verirsek $\mathbf e_2$, $\mathbf A$ matrisinin bir sütunu olur. $\mathbf A$ matrisinin
bir sütunuyla orantılı bir hata yalnızca o sütunun bilinmeyenini değiştirir, başka hiçbirini değiştirmez. $\mathbf A\mathbf z=\mathbf e_2b$ denkleminin tam çözümü, residual'ları sıfır olan $\mathbf z=(0,\dots,0,b)^\top$ vektörüdür.

```python
rng = np.random.default_rng(3)
n = 10                                                     # 4 BeiDou-2 and 6 BeiDou-3 satellites
az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(15, 80, n))
u = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
e2 = (np.arange(n) < 4).astype(float)
error = 15.0 * e2                                          # datum offset of the BeiDou-2 clocks [m]

one_clock = np.column_stack([-u, np.ones(n)])
own_bias = np.column_stack([one_clock, e2])
for name, A in (("one clock", one_clock), ("own bias ", own_bias)):
    z = np.linalg.lstsq(A, error, rcond=None)[0]
    print(name, "east, north, up [m]:", np.round(z[:3], 2) + 0.0, " residuals [m]:", np.round(np.abs(error - A @ z).max(), 2))
```

```text
one clock east, north, up [m]: [ 4.41 -2.44 13.67]  residuals [m]: 11.39
own bias  east, north, up [m]: [0. 0. 0.]  residuals [m]: 0.0
```

Bu örnekteki sayılar tek bir epokun kodu içindir. Gerçek bir PPP çözümünde faz buna direnir. Ölçülen şudur: Bir araba sürüşünde tek saatle gerçel değerli çözümün yatay hatası 18 cm'den 90 cm'ye çıktı ve tek bir epok
bile çözülemedi. Ayrı bir bias ile gerçel değerli çözüm, BeiDou-2'siz çözümden biraz daha iyi oldu (yükseklik RMS değeri 8.9 cm yerine 8.2 cm), ama fixed epokların sayısı biraz azaldı.

Bunun bedeli bir bilinmeyen daha olmasıdır: Tek bir epokta bir uydunun bilgisini tüketir. Kural şudur: **Saatleri ortak bir datumu paylaşmayan uydular bir alıcı saatini de paylaşmamalıdır.** GPS, Galileo ve GLONASS da aynı nedenle
birbirinden ayrılır ([13. bölüm](13-single-point-positioning.md)).

## 20.11 GPS Block IIF: yerinde durmayan üçüncü frekans

Block IIF denen GPS serisinin uyduları üçüncü frekans olarak L5 yayar. Güneş'in aydınlatması değişince L5'in uydu içindeki yolu, L1 ve L2'ninkinden farklı ısınır. Aradaki fark
saatler boyunca yavaşça değişir. [Montenbruck vd. (2012)][montenbruck-2012] bunu serinin ilk uydusunda, uydu saatinin görünürdeki bir değişimi olarak betimledi. Buna *frekanslar arası saat bias'ı* (inter-frequency clock bias) denir.

$\delta_1,\delta_2,\delta_5$, üç fazın uydudaki küçük ve yavaş değişen gecikmeleri olsun. Saat ürünleri L1 ve L2 ile yapılır. Bu iki frekansın gecikmelerini açıklayan saat $c'$ (metre cinsinden) ve
iyonosfer gecikmesi $I'$ şunları sağlar:

```math
\delta_1=c'-I',\qquad \delta_2=c'-\mu_2I'\qquad\Rightarrow\qquad I'=\frac{\delta_1-\delta_2}{\mu_2-1},\quad c'=\delta_1+I' \tag{20.28}
```

L1 ve L2'de geriye hiçbir şey kalmaz. L5'te de $c'-\mu_5I'$ kısmı açıklanmış olur, geriye kalan şudur:

```math
\delta_5-c'+\mu_5I' \tag{20.29}
```

Üç gecikme de aynı miktarda veya iyonosferin yaptığı biçimde değişirse (20.29) sıfırdır. Yoksa zamanla değişen bir L5 ambiguity'si olarak ortaya çıkar.

**Nasıl ölçülür.** Bu etki tek bir alıcıyla görülebilir. Ionosphere-free kombinasyonu bir kez L1 ve L2'den, bir kez de L1 ve L5'ten kurulur. Geometri, troposfer ve bütün saatler ikisinde de aynıdır, bu yüzden farkta birbirini götürürler. Geriye ambiguity'lerden gelen bir sabit ile
bias kalır. $\mathrm{IF}_{12}=(\mu_2\delta_1-\delta_2)/(\mu_2-1)=c'$ ve $\mathrm{IF}_{15}=(\mu_5\delta_1-\delta_5)/(\mu_5-1)$ ile, (20.29)'da $I'=c'-\delta_1$ yazarak şunu buluruz:

```math
\delta_5-c'+\mu_5I'=(\mu_5-1)\left(\mathrm{IF}_{12}-\mathrm{IF}_{15}\right),\qquad \mu_5-1=0.793 \tag{20.30}
```

pygnsslab ile üç istasyonda bir gün boyunca ölçüldü (studies/ppp_ar_convergence/results/l5_bias.txt): İki kombinasyonun bu farkındaki değişim, 3 ila 7 saatlik bir ark boyunca Block IIF uydularında 2.5 ile 15.6 cm arasındaydı; L5 yayan, daha yeni
öteki uydularda ise en çok 1.3 cm'ydi. (20.30)'a göre 15.6 cm, L5'te 12.4 cm eder. L5'in dalga boyu 25.5 cm'dir, demek ki bu yarım çevrimdir: Tam sayı özelliği kaybolur.

**Ne yapmalı.** Bias uyduya aittir ve bütün alıcılarda aynıdır. Öyleyse öteki uydu bias'ları gibi bir ağdan kestirilip yayımlanabilir. Yalnızca, bütün gün için tek bir sayı olmamalıdır.

* En iyi çare, L5 faz bias'ı **zamanın fonksiyonu** olan bir üründür. En çok kullandığımız ürün serisi ([Geng vd., 2022a][geng-2022a]), Block IIF uydularının L5 fazı için 15 dakikada bir, yani günde 96 değer, ötekiler için günde bir değer içerir. Kullanıcının yapması gereken tek şey her epokta doğru zamanın değerini almaktır. Ölçümümüzde bundan sonra
  değişimden geriye 0.4 ila 2.4 cm kaldı; öteki uydularda bu 0.2 ila 1.3 cm'dir. En büyük değer L5'te 0.07 çevrim eder ve ambiguity her zamanki gibi çözülebilir.
* Başka ürünlerde günde bir değer vardır veya L5 bias'ı hiç yoktur. Bunlarla çalışırken Block IIF uydularının L5'i **dışarıda bırakılabilir**.
* Ya da bias'ın **random walk** olarak değişmesine izin verilir ([5. bölüm](05-kalman-filter.md)) ve bu ambiguity çözülmez. $\sqrt{\mathrm s}$ başına 0.3 mm'lik bir süreç gürültüsüyle bias bir saatte $0.3\sqrt{3600}=18$ mm değişebilir.

Ürün bu değişimi zaten betimliyorsa son iki çare başka bir şey kazandırmaz. Bir saatlik oturumlarla yaptığımız denemelerde hiçbir şeyi değiştirmediler. Yalnızca bilgi atmış olurlar.

## 20.12 Farklı biçimlerde izlenen uydular

Son özel durumu alıcı yaratır. Bir frekansta çoğu zaman birkaç sinyal bulunur ve alıcı bunların birkaç ölçüsünü birden sunabilir. GPS L2'de, bütün uyduların yaydığı eski şifreli sinyal
ile yalnızca yenilerinde bulunan yeni sivil sinyal vardır ([IS-GPS-200][is-gps-200]). Bir program her uydu için "eldekinin en iyisini" alırsa uyduların bir kısmı bir sinyalle, bir kısmı öbürüyle ölçülmüş olur.

Alıcının faz bias'ı $\beta_{r}$, iki uydunun farkında ancak ikisi de aynı sinyal yolundan geçmişse yok olur. Geçmemişse fark, tam sayı olmayan $\beta_r^{\mathrm{(1)}}-\beta_r^{\mathrm{(2)}}$ terimini içerir. Bu yüzden:

> Tam sayılar yalnızca aynı sinyallerle izlenmiş uydular arasında kurulabilir. Bu uydular bir *grup* oluşturur.

Bir grubun bedeli nedir? Her grup kendi referans uydusunu ister. $g$ gruba dağılmış $m$ uydudan frekans başına $m-g$ tam sayı elde ederiz. Dokuz GPS uydusu tek grupta 8 tam sayı verir, dört grupta yalnızca 5. Üstelik
küçük gruplar kötü çözülür. Hareket halindeki bir arabayla yaptığımız denemelerin birinde GPS uyduları dört gruba bölünmüştü. Herhangi bir ambiguity'nin çözülebilmesi için gereken iki değişiklikten biri, bütün uyduları frekans başına tek bir sinyalle sınırlamaktı. *Bütün* uydularda bulunan biraz daha gürültülü bir sinyal,
her uydu için en iyi sinyali seçmekten iyidir.

İşi kolaylaştıran bir şey vardır. RINEX 3 formatında, aynı frekanstaki farklı sinyallerin fazları birbirine hizalanmıştır: Çeyrek çevrimlik bilinen kaymaları alıcı veya dönüştürücü program çıkarmıştır ([Romero, 2020][romero-2020]). Bu yüzden iki *alıcı*, her biri
bütün uydulara aynı davrandığı sürece, farklı sinyalleri izleyebilir. Örneğin rover L1P, base ise L1C izler. İkisinin farkı her uyduda aynıdır ve $d$ içinde kaybolur.

Kodlar ise hizalanmamıştır. Aynı frekanstaki iki kod sinyali arasında birkaç nanosaniyeye varan bias'lar vardır ve bunlar ürünlerle düzeltilmelidir ([8. bölüm](08-observation-equations.md)).

## 20.13 Sık yapılan hatalar

* **GLONASS için tek bir ortalama dalga boyu kullanmak.** Hata $(\lambda_i-\lambda_0)N_i$ kadardır. Birkaç çevrimlik bir artık ambiguity'de katlanılabilir, alıcının büyük başlangıç sayımında katlanılamaz.
* **Günde bir uydu bias'ını yeterli saymak.** GLONASS'ın narrow-lane bias'ları ve GPS Block IIF'in L5 bias'ları saatler içinde değişir.
* Ark sürerken **datum tam sayısını değiştirmek**, örneğin onu her epokta yeniden hesaplamak. O zaman öteki bütün uyduların tam sayıları değişir, eğim de değişir.
* **Tam sayıları mutlak sayılar gibi okumak.** Bunlar bir datuma ve bir eğime göredir. İki program farklı tam sayılar ve aynı konumu bulabilir.
* **Başlığa güvenmek.** Öngörülen eğim birçok alıcıda doğru, bazılarında yanlıştır.
* **Daha çok verinin yanlış bir minimumu yok edeceğine inanmak.** Bunu yalnızca daha çok uydu yapar.
* **GLONASS tam sayılarının her şeyi iyileştirmesini beklemek.** Az uydunun göründüğü yerde işe yararlar. İyi bir çözümü daha iyi yapmazlar.
* **BeiDou kuşaklarını uydu numarasından tanımak.** Numaralar yeni uydulara verilir. Güvenilir olan, anten dosyasında geçerlilik tarihleriyle birlikte yazan uydu türüdür.
* **Sinyalleri uydudan uyduya karıştırmak**, sonra da neden hiçbir şeyin çözülmediğine şaşmak.

## Özet

* GLONASS uyduları frekansla ayırır: $f(k)=f_0(1+k\delta)$ ve $\delta=1/2848$. Dalga boyu kanal başına 0.066 mm (G1) ve 0.085 mm (G2) değişir.
* $\lambda_iN_i-\lambda_rN_r$ ikili farkı tek bir dalga boyunun katı değildir. Referans tam sayının yerine koddan alınan bir datum tam sayısı konur; bunun sabit olması gerekir, doğru olması gerekmez. $M$ çevrimlik bir hata,
  kanal numarasıyla doğrusal değişen $M\lambda_0\delta(k_i-k_r)$ hatasını verir.
* $m$ uydunun tam sayılarından, saat ve bias eğimi bilinmeden yalnızca $m-2$ kombinasyon kestirilebilir; bu, kod bölmesindekinden bir eksiktir.
* Farklı marka alıcıların frekanslar arası bir $\gamma k$ bias'ı vardır; kanal başına birkaç santimetreye varır. Asıl nedeni kod ile faz arasındaki bir $B$ kayıklığıdır: $\gamma=B\delta$.
* Eğim, bir dalga boyu genişliğindeki bir aramayla bulunur. Tam sayılardan RMS uzaklık küçükse ve minimum tekse kabul edilir. Rastgele durumda RMS 0.29 çevrimdir.
* Önce öteki sistemler çözülür, sonra eğim belirlenir, ardından hepsi birlikte çözülür ve konumlar karşılaştırılır. Farkın kovaryansı $\mathbf Q_1-\mathbf Q_2$ matrisidir.
* PPP'de GLONASS tam sayıları bir ağdan gelen uydu bias'ları gerektirir. İşe yarar, ama kazanç getirmedi, çünkü ambiguity'ler ancak konum zaten iyiyken çözülebilir.
* BeiDou-2 kendi alıcı saat bias'ını ve kodda yükseklik açısına bağlı bir düzeltmeyi gerektirir (B1I'da 1.5 m, ionosphere-free kombinasyonda 3 m). GPS Block IIF'in L5'inde saatler içinde birkaç santimetreden bir desimetrenin üzerine kadar değişen bir bias vardır; bu, zamanın fonksiyonu olan bir uydu bias'ı gerektirir.
* Tam sayılar yalnızca aynı sinyallerle izlenen uydular arasında vardır.

## Alıştırmalar

**20.1** Bir GLONASS uydusunun kanal numarası $-4$'tür. İki frekansını, iki dalga boyunu, wide-lane dalga boyu $c/(f_1-f_2)$ ile narrow-lane dalga boyu $c/(f_1+f_2)$ değerlerini hesaplayın. Sonuçları $+6$ kanalıyla karşılaştırın.

**20.2** İki uydunun kanalları $-3$ ve $+5$'tir. Datum tam sayısı 40 çevrim yanlıştır. İkili farkın G1 ve G2'deki hatası milimetre ve çevrim cinsinden ne kadardır? Şu durumlarda bu bir sorun mudur: (a) $\gamma$ eğimi kestiriliyor,
(b) iki alıcı aynı markadır ve $\gamma=0$ varsayılıyor?

**20.3** Bir alıcı kod ile faz arasında $-71.94$ m kayıklık bildiriyor, bazın öteki alıcısı ise 0. Hangi eğimi öngörürsünüz ve datum kaç çevrim kayıktır? Bias göz ardı edilirse ikili fark G1'de kaç kanal uzaklıkta
yarım çevrim yanlış olur?

**20.4** (Kanıt) (20.11) kombinasyonunun $d$ içermediğini ve bir $\gamma k$ bias'ının $\gamma/\Lambda$ ile orantılı bir büyüklüğe indiğini gösterin. Kanal başına $\gamma=25$ mm ve $-7$, $0$, $6$ kanalları için bu kalan ne kadardır? 20.5 kısmındaki arama için
bu ne anlama gelir?

**20.5** (Kanıt) (20.23)'ü bir kez daha, eşit doğrulukta önce $n_1$, sonra $n_2>n_1$ ölçüyle belirlenen tek bir bilinmeyen için, iki ortalamanın farkının varyansını doğrudan hesaplayarak türetin.

**20.6** Ionosphere-free ambiguity (20.25), $\beta_{WL} N_{WL}$ terimini içerir. $\beta_{WL}/\lambda_{NL}=f_2/(f_1-f_2)$ olduğunu ve bunun GLONASS için tam olarak 3.5 ettiğini gösterin. Wide-lane tam sayısı bir yanlışsa narrow-lane'in kesirli kısmına ne olur? İki yanlışsa ne olur?

**20.7** (Bilgisayar) 20.5 kısmındaki simülasyonu değiştirin: (a) 5 ve 12 mm'lik sabit hatalar; (b) kanal numaralarının hepsi çift olan dokuz uydu. Kontrasta da bakın. (b) durumunda gördüğünüzü $J$ fonksiyonunun dört özelliğinden hangisi açıklar?

**20.8** L2'de on bir GPS uydusu izleniyor; dördü yalnızca sivil sinyalle, yedisi yalnızca şifreli sinyalle. L2'de kaç tane tam sayı ikili fark vardır? Alıcılardan birinde on bir uydunun hepsi için sivil sinyal, öbüründe hepsi için şifreli
sinyal bulunsaydı kaç tane olurdu?

## Nerede kullanılıyor

* `gnss.frequency`, `gnss.wavelength`: kanala göre frekanslar; `positioning.glonass.channel_table` kanal numaralarını gözlem ve navigasyon dosyalarından toplar.
* `positioning.glonass`: `datum_offsets` (20.22)'yi, `header_ifb_rate` (20.16)'yı, `IFBCalibrator` 20.5 kısmındaki kurallarla (20.18) aramasını, `consistent` (20.24) testini, `widelane_rate` ise wide-lane'in sabit kayıklığı ile eğimini bulan aramayı uygular.
* `positioning.relative`, 20.6 kısmındaki adımları her epokta yürütür (`glonass_ar`, `glonass_ifb`, `glonass_ifb_rate` seçenekleri).
* `positioning.glonass_bias`, (20.26)'daki uydu bias'larını bir ağdan kestirir; `positioning.ppp` bunları kullanır.
* `models.beidou`: `classify` kuşağı ve yörünge türünü bulur, `code_variation_correction` 20.10 kısmındaki tabloyu içerir. BeiDou-2 yalnızca istenirse kullanılır (`beidou2=True`); o zaman kendi saat bias'ı olur (`beidou2_isb`).
* `positioning.ppp_uc`, ürünün uydu faz bias'larını epok epok uygular; böylece 15 dakikada bir verilen bir bias izlenmiş olur (20.11 kısmı). `ifcb` seçeneği (`"exclude"` veya `"estimate"`), günde bir değer veren ürünler içindir.
* `positioning.network.common_signals` ve `restrict_signals`, bütün uydular için frekans başına tek bir sinyal seçer.

Yazılımdaki basitleştirmeler: Eğim oturum boyunca sabittir ve kanal numarasıyla tam doğrusaldır; GLONASS kodunun bias'ları kestirilmez, koda yalnızca daha küçük ağırlık verilir; uncombined PPP ve ağ RTK'sı, GLONASS ambiguity'lerini
çözmez.

## Okuma önerileri

* [GLONASS ICD][glonass-icd]: frekans planı ve sinyaller.
* [Wanninger (2012)][wanninger-2012]: birçok alıcının ölçülmüş frekanslar arası bias'ları.
* [Sleewaegen vd. (2012)][sleewaegen-2012]: bias'ların kökeni; çok rahat okunur.
* [Banville vd. (2013)][banville-2013]: karışık marka alıcılar arasında, dış kalibrasyon olmadan tam sayılar; datum özenle ele alınır.
* [Teunissen (2019)][teunissen-2019]: GLONASS ikili farkları için, tam sayıları kestirilebilen bir model.
* [Ge vd. (2008)][ge-2008], [Geng ve Bock (2016)][geng-bock-2016]: GPS ve GLONASS için bir ağdan uydu bias'ları.
* [Wanninger ve Beer (2015)][wanninger-beer-2015], [Guo vd. (2016)][guo-2016]: BeiDou-2'nin kod değişimleri ve düzeltilmesi.
* [Montenbruck vd. (2012)][montenbruck-2012]: GPS Block IIF uydularının saat değişimleri.

[banville-2013]: appendix-e-bibliography.md#banville-2013
[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[ge-2008]: appendix-e-bibliography.md#ge-2008
[geng-2022a]: appendix-e-bibliography.md#geng-2022a
[geng-bock-2016]: appendix-e-bibliography.md#geng-bock-2016
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[guo-2016]: appendix-e-bibliography.md#guo-2016
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[montenbruck-2012]: appendix-e-bibliography.md#montenbruck-2012
[romero-2020]: appendix-e-bibliography.md#romero-2020
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[sleewaegen-2012]: appendix-e-bibliography.md#sleewaegen-2012
[steigenberger-2013]: appendix-e-bibliography.md#steigenberger-2013
[teunissen-2019]: appendix-e-bibliography.md#teunissen-2019
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wanninger-2012]: appendix-e-bibliography.md#wanninger-2012
[wanninger-beer-2015]: appendix-e-bibliography.md#wanninger-beer-2015
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
