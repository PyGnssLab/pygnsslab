# 22. Ağ dengelemesi

Bir baz, iki nokta arasındaki vektörü birkaç milimetre doğrulukla verir. Çok sayıda bazdan çok sayıda noktanın koordinatlarını nasıl elde ederiz, yanlış bir bazı nasıl buluruz ve koordinatlar gerçekte ne kadar doğrudur? Bu bölüm, [4. bölümdeki](04-least-squares.md) en küçük kareler yöntemini [18. bölümün](18-baselines.md)
sonuçlarına uyguluyor ve [14. bölümdeki](14-data-quality.md) outlier (kaba hatalı ölçü) aramasını kullanıyor. Koordinatlar yer merkezlidir ([3. bölüm](03-coordinates.md)); doğu, kuzey ve yukarı bileşenleri gerektiğinde vektörler döndürülür.

## 22.1 Tek bir baz neden yetmez

Bir ölçmeci anteni sehpaya kurar, nokta işaretinden (marker) yüksekliğini 1.532 m ölçer ve deftere 1.482 m yazar. Bütün oturumun ölçüleri kusursuzdur. Ambiguity'ler çözülmüştür, residual'lar küçüktür, yükseklik için hesaplanan standart sapma 3 mm'dir. Ve noktanın yüksekliği 5 cm yanlıştır.

Bu bazın hiçbir analizi bu hatayı ortaya çıkaramaz, çünkü 5 cm daha alçakta duran bir anten pekâlâ mümkündür. Nokta işaretinin üzerinde merkezlenmemiş bir anten, yanlış bir anten tipi ve başka bir referans çerçevesine ait base koordinatları için de durum aynıdır. Hatayı ortaya çıkaran, aynı noktaya giden ikinci ve *bağımsız* bir yoldur: başka bir istasyondan başka bir baz veya
yeni bir kurulumla ikinci bir oturum. O zaman iki sonuç uyuşmaz ve bir şeyin yanlış olduğunu biliriz. Üçüncü bir yolla *neyin* yanlış olduğunu da biliriz.

**Ağ**, gerekenden fazla bazla birbirine bağlanmış noktalar kümesidir. 4. bölümdeki gibi iki kazanç vardır: Koordinatların doğruluğu artar ve hatalar görünür hale gelir. Uygulamada ikincisi daha önemlidir.

## 22.2 Gözlem denklemleri

$\mathbf x_i$, $i$ istasyonunun koordinatları, yani üç elemanlı bir vektör olsun. $i$ noktasından $j$ noktasına giden baz, aradaki farkın bir ölçüsüdür ([Ghilani, 2017][ghilani-2017], 17. bölüm):

```math
\mathbf y_{ij}=\mathbf x_j-\mathbf x_i+\mathbf e_{ij},\qquad \mathrm{Cov}(\mathbf e_{ij})=\mathbf R_{ij}, \tag{22.1}
```

Burada $\mathbf R_{ij}$, bazla birlikte gelen $3\times3$ kovaryans matrisidir. Denklemler doğrusaldır. İterasyon gerekmez; yaklaşık koordinatlar da yalnızca sayıları küçük tutmak için gerekir.

**Elle çözülen bir üçgen.** A istasyonu biliniyor, B ve C aranıyor. Üç bazın hepsi ölçülmüş. Yalnızca bir bileşene, örneğin doğuya bakıyor ve bütün bazlara aynı $\sigma^2$ varyansını veriyoruz. Metre cinsinden ve A sıfırda iken:

```math
y_{AB}=8000.003,\qquad y_{AC}=2999.998,\qquad y_{BC}=-5000.011 .
```

Bilinmeyenler $x_B$ ve $x_C$'dir. Tasarım matrisinin her satırı bir baza aittir; bazın başlangıcı için $-1$, sonu için $+1$ içerir. A bilindiği için onun sütunu yoktur:

```math
\begin{pmatrix}y_{AB}\\y_{AC}\\y_{BC}\end{pmatrix}=\begin{pmatrix}1&0\\0&1\\-1&1\end{pmatrix}\begin{pmatrix}x_B\\x_C\end{pmatrix}+\mathbf e,\qquad
\mathbf N=\mathbf A^\top\mathbf A=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad \mathbf N^{-1}=\frac13\begin{pmatrix}2&1\\1&2\end{pmatrix}. \tag{22.2}
```

Sağ taraf $\mathbf b=(y_{AB}-y_{BC},\ y_{AC}+y_{BC})=(13000.014,\ -2000.013)$ olur. Çözüm $x_B=\frac13(2\cdot13000.014-2000.013)=8000.005$ ve $x_C=\frac13(13000.014-2\cdot2000.013)=2999.996$ değerlerini verir.

$\hat v=y-\hat y$ residual'larına bakın: AB için $-2$ mm, AC için $+2$ mm, BC için $-2$ mm. Bunun basit bir yorumu vardır. A, B, C, A yolu başlangıca geri dönmelidir. Ölçülen vektörler ise dönmez:

```math
w=y_{AB}+y_{BC}-y_{AC}=8000.003-5000.011-2999.998=-0.006\ \mathrm m .
```

Bu, lupun (loop) **kapanma hatasıdır** (misclosure). Bazlar eşit doğrulukta olduğu için dengeleme bunu üç eşit parçaya bölmüştür.

Varyanslara gelelim: Üçüncü baz eklenmeden önce $\sigma_{x_B}^2=\sigma^2$ idi. Şimdi $\frac23\sigma^2$ oldu; standart sapma %18 azaldı. Redundancy sayıları (4.17), her baz için $1-\frac23=\frac13$ değerindedir ve toplamları 1'dir. Gerekenden bir ölçü fazla, bir serbestlik derecesi.

**Genel kural.** İstasyon başına üç bileşen ve herhangi kovaryanslar olduğunda, sayıların yerini $3\times3$ blokların alması dışında hiçbir şey değişmez. $i$ noktasından $j$ noktasına giden bazın ağırlığı $\mathbf W_{ij}=\mathbf R_{ij}^{-1}$ ise normal denklemlere katkısı şudur:

```math
\begin{aligned}
&+\mathbf W_{ij}\ \text{şu bloklara:}\ (i,i)\ \text{ve}\ (j,j),\qquad -\mathbf W_{ij}\ \text{şu bloklara:}\ (i,j)\ \text{ve}\ (j,i),\\
&-\mathbf W_{ij}\mathbf y_{ij}\ \text{şu vektöre:}\ \mathbf b_i,\qquad +\mathbf W_{ij}\mathbf y_{ij}\ \text{şu vektöre:}\ \mathbf b_j .
\end{aligned} \tag{22.3}
```

Normal denklem matrisi bu katkıların toplamıdır. Bilinen istasyonların blokları, koordinatları ölçülerden çıkarıldıktan sonra silinir.

## 22.3 Luplar

Dengelemeye geçmeden önce luplara bakılabilir ([Ghilani, 2017][ghilani-2017], 17. bölüm). Üçgen oluşturan üç baz için:

```math
\mathbf w=\mathbf y_{ab}+\mathbf y_{bc}+\mathbf y_{ca},\qquad \mathrm{Cov}(\mathbf w)=\mathbf R_{ab}+\mathbf R_{bc}+\mathbf R_{ca}, \tag{22.4}
```

Ters yönde ölçülmüş bir baz buraya ters işaretle girer. Bu kovaryans, bağımsız bazlar için geçerlidir. Bazları 5 mm doğrulukta olan bir ağda 5 cm'lik bir kapanma hatası, üç bazdan birinin yanlış olduğunu söyler; hangisi olduğunu, birinciyle bir kenarı ortak olan ikinci bir lup söyler.

Kaç bağımsız lup vardır? $n$ istasyonlu bir ağı birbirine bağlamaya $n-1$ baz ancak yeter; buna *ağaç* (tree) denir. Eklenen her baz bir lupu kapatır. $b$ baz varsa $b-(n-1)$ bağımsız lup ve aynı sayıda fazla (redundant) vektör vardır. Dengeleme bütün bu bilgiyi bir seferde ve doğru ağırlıklarla kullanır. Luplar ise bakıp görmek için bir araçtır.

**Hiçbir şey söylemeyen bir lup.** Üç alıcı aynı anda ölçüm yaparsa ve üç baz aynı ölçülerden hesaplanırsa, anten yükseklikleri ne kadar yanlış olursa olsun lupları neredeyse kusursuz kapanır. B noktasının anten yüksekliği $\mathbf y_{ab}$ vektörüne artı, $\mathbf y_{bc}$ vektörüne eksi işaretle girer ve toplamda yok olur. 22.5 kısmı bu konuya geri dönüyor.

## 22.4 Datum

**Eksiklik.** Bazlar ağın biçimini belirler, yerini belirlemez. Bütün istasyonlar aynı vektör kadar kaydırılırsa hiçbir fark değişmez. Bu yüzden *bütün* istasyonları içeren normal denklem matrisinin rank eksikliği 3'tür (4.10 kısmı). Uzunluk ağlarından farklı olarak bundan başka serbestlik yoktur, çünkü vektörler yönlendirmeyi ve ölçeği içerir.

**Sabit istasyonlar.** Koordinatları bilinen bir istasyon bu eksikliği giderir. Residual'lar, ağın biçimi ve bazların testi hangi istasyonun seçildiğine bağlı değildir. Sabit koordinatlardaki bir hata bütün ağı aynı miktarda kaydırır ve *görünmez*. (Bazların kendisini de biraz bozar, 18. bölüm.)

**İki veya daha çok sabit istasyon**, gereken en az sayıdan fazladır. Bu durumda aralarındaki bilinen fark ek bir koşuldur. A ile D sabit olsun; B ile C bunların arasında bulunsun ve A-B, B-C, C-D eşit doğrulukta üç bazla bağlansın; D'nin verilen koordinatı da $\delta$ kadar yanlış olsun. A'dan D'ye ölçülen yol, verilenden $\delta$ kadar farklıdır. Dengeleme bu farkı bir kapanma hatası gibi dağıtır:
her baza $\delta/3$. B $\delta/3$ kadar, C ise $2\delta/3$ kadar yanlış olur. Hata bütün ağa yayılır ve her baz, sorumlusu olmadığı $\delta/3$ kadar bir residual alır. Residual testi sabit istasyonu değil, bazları gösterir.

Öyleyse önce *tek* bir sabit istasyonla dengeleyin. Sonra öteki bilinen istasyonları verilen koordinatlarıyla karşılaştırın. Belirsizlikleri içinde uyuşuyorlarsa hepsini sabitleyin.

**Serbest ağ.** Bazen hiçbir istasyon öne çıkarılmayı hak etmez, örneğin yalnızca bir yapının deforme olup olmadığı öğrenilmek isteniyorsa. O zaman bütün düzeltmelerin *ortalamasının* sıfır olmasını isteriz: Yaklaşık $\mathbf x_0$ koordinatlarının merkezi olduğu yerde kalır. $n$ istasyon ve bir bileşen için bu, $\mathbf G=(1,1,\dots,1)/\sqrt n$ olmak üzere $\mathbf G \Delta\mathbf x=0$ koşuludur. Üç bileşen için $\mathbf G$ böyle üç satırdan oluşur:

```math
\mathbf G=\frac{1}{\sqrt n}\,(\mathbf I_3\ \ \mathbf I_3\ \cdots\ \mathbf I_3),\qquad \mathbf G\mathbf G^\top=\mathbf I_3,\qquad \mathbf N\mathbf G^\top=\mathbf 0 . \tag{22.5}
```

Son denklem, ortak bir kaymanın hiçbir şeyi değiştirmediğini söyler. Bu koşullara **iç koşullar** (inner constraints) denir ([Koch, 1999][koch-1999]). Tekil sistemi bunlarla nasıl çözeriz? Koşulu, keyfi bir $s>0$ ağırlığıyla sanal ölçü olarak ekleriz; böylece matris tekil olmaktan çıkar: $\mathbf N+s \mathbf G^\top\mathbf G$. $\mathbf Q$, $\mathbf N\mathbf Q=\mathbf I-\mathbf G^\top\mathbf G$ ve $\mathbf G\mathbf Q=\mathbf 0$ özelliklerini taşıyan matris olsun. O zaman

```math
(\mathbf N+s\,\mathbf G^\top\mathbf G)\Bigl(\mathbf Q+\frac1s\,\mathbf G^\top\mathbf G\Bigr)=\underbrace{\mathbf N\mathbf Q}_{\mathbf I-\mathbf G^\top\mathbf G}+\underbrace{\tfrac1s\,\mathbf N\mathbf G^\top\mathbf G}_{\mathbf 0}+\underbrace{s\,\mathbf G^\top\mathbf G\mathbf Q}_{\mathbf 0}+\mathbf G^\top\mathbf G\mathbf G^\top\mathbf G=\mathbf I ,
```

olur ve buradan şu çıkar:

```math
\mathbf Q=(\mathbf N+s\,\mathbf G^\top\mathbf G)^{-1}-\frac1s\,\mathbf G^\top\mathbf G,\qquad \Delta\hat{\mathbf x}=\mathbf Q\,\mathbf b . \tag{22.6}
```

$\mathbf Q$, $s$ değerine bağlı değildir. $\mathbf G\mathbf Q=\mathbf 0$ olduğu için çözüm $\mathbf G\Delta\hat{\mathbf x}=\mathbf 0$ koşulunu sağlar. (Matematikte $\mathbf Q$ matrisine $\mathbf N$ matrisinin *sözde tersi* (pseudo-inverse) denir.) Sayısal hesap için $s$, $\mathbf N$ matrisinin elemanlarının büyüklüğünde seçilir.

**Bu seçimin özelliği.** $\mathbf x'$, başka herhangi bir minimal datumla, örneğin tek bir sabit istasyonla bulunan ve kovaryansı $\mathbf Q'$ olan çözüm olsun. Bunun biçimi aynıdır, yalnızca bir kaymayla ayrılır. Ortalamayı çıkarmak serbest çözümü verir: $\mathbf P=\mathbf I-\mathbf G^\top\mathbf G$ olmak üzere $\Delta\hat{\mathbf x}=\mathbf P \Delta\mathbf x'$. Bütün varyanslarının toplamı şudur:

```math
\mathrm{tr}(\mathbf P\mathbf Q'\mathbf P)=\mathrm{tr}(\mathbf Q'\mathbf P)=\mathrm{tr}(\mathbf Q')-\mathrm{tr}(\mathbf G\mathbf Q'\mathbf G^\top)\ \le\ \mathrm{tr}(\mathbf Q') , \tag{22.7}
```

çünkü çıkarılan matris bir kovaryanstır (ortalamanın kovaryansı) ve negatif köşegen elemanı yoktur. İç koşullar ortalama olarak en küçük varyansları verir. Bu, ağın daha iyi olduğu anlamına gelmez. Koordinatların belirsizliği her zaman bir datuma göredir: A istasyonu sabitse bunlar *A'ya göre*, serbest ağda ise *merkeze göre* belirsizliklerdir. Datuma bağlı olmayan büyüklüklerin,
örneğin iki istasyon arasındaki farkın varyansı ikisinde de aynıdır.

![Aynı simüle ağın, bir istasyon sabitken ve serbest ağ olarak hata elipsleri](figures/ch22-datum.svg)

*Şekil 22.1. Aynı simüle ağ, %95 hata elipsleriyle (büyütülmüş); solda A istasyonu sabit tutulmuş, sağda serbest ağ. Elipsler datuma bağlıdır: Solda A'dan uzaklaştıkça büyürler, sağda merkeze yakın yerde en küçüktürler.*

## 22.5 Kaç baz bağımsızdır?

Dört alıcı aynı anda ölçüm yapıyor. Verilerinden altı baz hesaplanabilir. Bu, $6-3=3$ fazla vektörü olan bir ağ mıdır?

Hayır. Her alıcının kendi ölçülerinden bulacağı konumu düşünün. Bunun $\mathbf e_i$ hatası, $i$ istasyonunun gürültüsü ve multipath'idir (uydu saatlerininki gibi hepsinde ortak olan hatalar farklarda birbirini götürür). Her baz bu hatalardan ikisinin farkını taşır: $\mathbf y_{ij}-(\mathbf x_j-\mathbf x_i)=\mathbf e_j-\mathbf e_i$. A'dan çıkan üç baz bütün $\mathbf e_i-\mathbf e_A$ farklarını belirler ve öteki bazların her biri bunların
bir kombinasyonudur: $\mathbf y_{BC}=\mathbf y_{AC}-\mathbf y_{AB}$, hem de *tam olarak*. Ek bazlar yeni hiçbir şey içermez.

**Bir oturumda $n$ istasyon varsa $n-1$ bağımsız baz vardır ([Ghilani, 2017][ghilani-2017], 17. bölüm).** Bütün çiftlerin sayısı, $n(n-1)/2$, çok daha büyüktür.

Hepsi bağımsızmış gibi kullanılırsa ne olur? Bir bileşen alalım, her bazın varyansı $q$ olsun ve bir istasyonu sabitleyelim. (22.3)'e göre öteki $n-1$ istasyonun normal denklem matrisinde köşegende $(n-1)/q$, köşegen dışında $-1/q$ bulunur: $\mathbf N=\frac1q(n\mathbf I-\mathbf J)$; burada $\mathbf J$ bütün elemanları bir olan matristir. Tersi $\frac qn(\mathbf I+\mathbf J)$ olur; bu, $\mathbf J\mathbf J=(n-1)\mathbf J$ ile sınanabilir. Bir koordinatın hesaplanan varyansı şöyle çıkar:

```math
\frac{2q}{n}\qquad\text{gerçek değer yerine}\quad q . \tag{22.8}
```

Altı istasyonda standart sapmalar $\sqrt3$ kat küçük çıkar. Daha kötüsü, bütün luplar kapanır, residual'lar sıfırdır ve gösterişli bir redundancy'ye karşın varyans faktörü sıfırdır. Ağ kusursuz görünür, *çünkü* hiçbir şey denetlenmemektedir. Bu oturumda yanlış olan bir anten yüksekliği fark edilmeden kalır.

**Geriye kalan korelasyon.** Bir ağacın $n-1$ bazı bile birbirinden bağımsız değildir, çünkü ortak istasyonları vardır. Tek bir istasyonun varyansı $\sigma_e^2$ ise:

```math
\mathrm{Cov}(y_{AB},\,y_{AC})=\sigma_e^2=\tfrac12\,\mathrm{Var}(y_{AB}),\qquad \mathrm{Cov}(y_{AB},\,y_{BC})=-\sigma_e^2 . \tag{22.9}
```

Aynı istasyondan başlayan bazlar arasında yüzde $+50$, ardışık bazlar arasında yüzde $-50$ korelasyon vardır. İkili farkların tam kovaryansı da aynı şeyi gösterir. $\mathbf D_r$, $n$ istasyon arasındaki; $\mathbf D_s$, $m$ uydu arasındaki farkları kursun; ikisi de (4.25)'teki $\mathbf D$ gibidir. Farkı alınmamış bütün ölçüler bağımsızsa ve varyansları $\sigma^2$ ise, önce baza, baz içinde de uyduya göre sıralanmış ikili farkların kovaryansı şudur:

```math
\sigma^2\,(\mathbf D_r\mathbf D_r^\top)\otimes(\mathbf D_s\mathbf D_s^\top),\qquad
\mathbf D_r\mathbf D_r^\top=\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix}\ \text{dört istasyon için}. \tag{22.10}
```

$\otimes$ işareti (Kronecker çarpımı), birinci matrisin her elemanının ikinci matrisin bütünüyle çarpıldığı anlamına gelir. Baz baz hesap yapan bir program yalnızca köşegendeki $2\sigma^2\mathbf D_s\mathbf D_s^\top$ bloklarını kullanır. Bunların yanındaki $\sigma^2\mathbf D_s\mathbf D_s^\top$ blokları, bazlar arasındaki yitirilen korelasyonlardır. Bir oturumun bütün istasyonlarını tek bir dengelemede işleyen programlarda bu sorun yoktur.

**Hesaplanmış bazlarla ne yapmalı?**

* Oturum başına, ağaç oluşturan yalnızca $n-1$ baz kullanın.
* Her oturumda *başka* bir ağaç seçin. O zaman her istasyona farklı yollardan ulaşılır ve oturumlar birbirini denetler.
* Oturumlar arasında antenleri yeni bir yükseklikle yeniden kurun. Yerinden kaldırılmayan anten, hatasını bütün oturumlarda yineler ve bunu hiçbir dengeleme görmez.

Ağaçların içindeki ihmal edilen korelasyonlar, kestirimin doğruluğunu ulaşılabilecek olandan biraz düşürür, kovaryansını da biraz bozar. Bir sonraki kısımda anlatılan hataların yanında bu zararsızdır.

```python
import numpy as np

n, q = 6, 1.0
pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
rng = np.random.default_rng(22)


def design(edges, n):
    A = np.zeros((len(edges), n))
    for k, (i, j) in enumerate(edges):
        A[k, i], A[k, j] = -1.0, 1.0
    return A


tree = design([(0, j) for j in range(1, n)], n)[:, 1:]      # station 0 is fixed
full = design(pairs, n)[:, 1:]
print("computed sigma of a coordinate, tree     :", np.sqrt(np.linalg.inv(tree.T @ tree)[0, 0] * q).round(3))
print("computed sigma of a coordinate, all pairs:", np.sqrt(np.linalg.inv(full.T @ full)[0, 0] * q).round(3))

errors, factors = [], []
for _ in range(2000):
    e = np.sqrt(q / 2) * rng.normal(size=n)                 # error of every station, once per session
    y = design(pairs, n) @ e
    x = np.linalg.lstsq(full, y, rcond=None)[0]
    errors.append(x[0])
    factors.append(np.sum((y - full @ x)**2) / q / (len(pairs) - (n - 1)))
print("real sigma with all pairs                :", np.std(errors).round(3))
print("variance factor with all pairs           :", f"{np.mean(factors):.3f}")
```

```text
computed sigma of a coordinate, tree     : 1.0
computed sigma of a coordinate, all pairs: 0.577
real sigma with all pairs                : 0.985
variance factor with all pairs           : 0.000
```

## 22.6 Varyans faktörü bazlar hakkındaki gerçeği söyler

Bir baz programının verdiği kovaryans matrisi, programın varsaydığı gürültüden ve ölçü sayısından çıkar. Program bütün epokların hatalarını bağımsız sayar. Gerçek hatalar, yani yansımalar ve atmosferden geriye kalanlar, dakikalarca, hatta saatlerce sürer. Bunun ne demek olduğunu 4.8 kısmında hesaplamıştık: Standart sapmalar birkaç kat küçük çıkar.

Tek bir bazın içinde bunu kimse fark etmez. Bağımsız oturumları olan bir ağda ise bazlar *gerçek* hataları kadar birbiriyle çelişir. Varyans faktörü

```math
\hat\sigma_0^2=\frac{\sum\hat{\mathbf v}_{ij}^\top\mathbf R_{ij}^{-1}\hat{\mathbf v}_{ij}}{f},\qquad f=3\,(b-n+n_{\text{fixed}})\quad(\text{serbest ağ: }f=3\,(b-n+1)) \tag{22.11}
```

bu çelişkileri vaat edilen doğrulukla karşılaştırır. 9 değeri, hataların bildirilenden üç kat büyük olduğu anlamına gelir. Bu bütün bazlar için aynı ölçüde geçerliyse koordinatlar doğru kalır, kovaryansları ise (4.23)'teki gibi $\hat\sigma_0^2$ ile çarpılmalıdır. 1'in altında bir değer, belirsizlikleri küçültme izni vermez: Birazdan göreceğimiz gibi küçük bir ağda bu çoğu zaman rastlantıyla olur.

**1'den anlamlı ölçüde farklı mı?** Bildirilen kovaryanslar doğru olsaydı $f\hat\sigma_0^2$, $f$ serbestlik dereceli ki-kare dağılımına uyardı. Bu dağılımın kuantilleri tablolarda bulunur. Programlar için iyi bir yaklaşık formül vardır ([Wilson ve Hilferty, 1931][wilson-hilferty-1931]). Bu formül nereden gelir? $X=\chi_f^2/f$ değişkeninin ortalaması 1, varyansı $2/f$ değerindedir ve dağılımı çarpıktır. Bir $X^h$ kuvveti neredeyse simetrik yapılabilir. $X^h$, 1 çevresinde
ikinci dereceye kadar açılırsa şu bulunur:

```math
E(X^h)\approx1+\frac{h(h-1)}{2}\cdot\frac2f,\qquad \mathrm{Var}(X^h)\approx h^2\cdot\frac2f . \tag{22.12}
```

$X$ değişkeninin üçüncü merkezi momenti $8/f^2$'dir. $X^h$ için bu moment, baskın mertebede $h^3\cdot\frac{8}{f^2}+3h^3(h-1)\bigl(\frac2f\bigr)^2=\frac{4h^3}{f^2}(3h-1)$ olur. $h=\frac13$ için sıfırlanır. Demek ki $X$ değişkeninin *küp kökü* neredeyse normal dağılımlıdır; ortalaması $1-\frac{2}{9f}$, varyansı $\frac{2}{9f}$ değerindedir. Standart normal bir değişkenin $u$ değerine karşılık gelen kuantil şudur:

```math
\chi_f^2\approx f\left(1-\frac{2}{9f}+u\sqrt{\frac{2}{9f}}\right)^3 . \tag{22.13}
```

$u=\pm1.96$ yazınca, bütün varyans faktörlerinin %95'inin rastlantıyla arasında kaldığı sınırlar elde edilir:

```python
def chi2_factor(u, f):
    c = 2 / (9 * f)
    return max(1 - c + u * np.sqrt(c), 0)**3


rng = np.random.default_rng(0)
print("  f   limits (22.13)    simulated")
for f in (3, 9, 24, 75):
    s = np.sort(rng.chisquare(f, 400_000) / f)
    print(f"{f:3d}   {chi2_factor(-1.96, f):.2f} to {chi2_factor(1.96, f):.2f}    {s[10_000]:.2f} to {s[390_000]:.2f}")
```

```text
  f   limits (22.13)    simulated
  3   0.06 to 3.11    0.07 to 3.12
  9   0.30 to 2.11    0.30 to 2.12
 24   0.52 to 1.64    0.52 to 1.64
 75   0.71 to 1.34    0.71 to 1.34
```

Üç serbestlik derecesiyle 0.07 ile 3.1 arasındaki her değer normaldir. Küçük bir ağ kendi doğruluğunu bilmez.

**Varyans faktörünün görmediği hatalar:** bir istasyonun bütün bazlarında aynı olan bir hata (yerinden kaldırılmayan anten), datumdaki bir hata ve uzunlukla orantılı bir hata (ölçek), çünkü bu sonuncusu bütün üçgenlerin boyutunu değiştirir ama onları açmaz.

## 22.7 Uzunlukla büyüyen hatalar

Bazı hatalar mesafeye bağlı değildir (merkezleme, anten yüksekliği, multipath). Bazıları ise onunla büyür: troposfer ve iyonosferden geriye kalanlar, yörünge hataları. Yaygın bir betimleme şudur ([Ghilani, 2017][ghilani-2017]):

```math
\sigma^2=a^2+(b\,L)^2, \tag{22.14}
```

Burada $a$ milimetre, $b$ ise kilometre başına milimetre cinsindendir (1 mm/km, $10^{-6}$ yani 1 ppm eder). Bir ağda hem 1 km hem de 100 km uzunluğunda bazlar varsa hepsi için tek bir varyans faktörü doğru değildir: Uzun bazlar bildirilenden beş kat kötü, kısalar ise hiç kötü olmayabilir. O zaman aralarındaki ağırlıklar yanlış olur. Çare, her bazın kovaryans matrisine dengelemeden *önce* (22.14)'ü eklemektir:

```math
\mathbf R_{ij}\ \leftarrow\ \mathbf R_{ij}+\bigl(a^2+b^2L_{ij}^2\bigr)\,\mathbf I , \tag{22.15}
```

$a$ ve $b$, varyans faktörü hem kısa hem de uzun bazlar için yaklaşık 1 olacak biçimde seçilir. Yatay bileşenlerde, saatler süren oturumlar için $b\approx10^{-7}$ (0.1 mm/km) temkinli bir değerdir; [Eckl vd. (2001)][eckl-2001] hassas yörüngelerle 25 ile 300 km arasında mesafeye neredeyse hiç bağlılık bulmadı.

## 22.8 Yanlış bazların aranması

Kurallar 4.14 kısmındaki kurallardır; üç de ek vardır.

**Bir bazın redundancy sayısı.** Bir bazın üç bileşeni vardır. Bu bazın, öteki bazların denetlediği payı şudur:

```math
r_{ij}=\tfrac13\,\mathrm{tr}\bigl(\mathbf Q_{\hat v}\,\mathbf R_{ij}^{-1}\bigr),\qquad \mathbf Q_{\hat v}=\mathbf R_{ij}-\mathbf Q_{\hat y},\qquad \mathbf Q_{\hat y}=\mathbf Q_{ii}+\mathbf Q_{jj}-\mathbf Q_{ij}-\mathbf Q_{ji} . \tag{22.16}
```

$\mathbf Q_{\hat y}$, dengelenmiş vektörün kovaryansıdır ve koordinatların kovaryansının bloklarından kurulur. Bir istasyonun tek bağlantısı olan bazda $r=0$ olur. Residual'ı sıfırdır ve hatası olduğu gibi istasyonun koordinatlarına geçer. Bütün $3r_{ij}$ değerlerinin toplamı $f$ eder.

**Standartlaştırılmış residual.** Yanlış yere kurulmuş veya eğik duran bir anten kendini doğu, kuzey veya yukarı yönünde gösterir. Bu yüzden residual, 3. bölümdeki $\mathbf E$ dönme matrisiyle bu yönlere döndürülür, $\hat{\mathbf v}'=\mathbf E\hat{\mathbf v}$ ve $\mathbf Q_{\hat v'}=\mathbf E\mathbf Q_{\hat v}\mathbf E^\top$, ve her bileşen kendi standart sapmasına bölünür ([Baarda, 1968][baarda-1968]):

```math
t_c=\frac{\hat v'_c}{\sqrt{(\mathbf Q_{\hat v'})_{cc}}},\qquad c=\text{doğu, kuzey, yukarı} . \tag{22.17}
```

Üç değerin en büyüğü bazın test değeridir.

**Bilinmeyen düzey.** Bildirilen doğrulukların belli bir çarpan kadar fazla iyimser olduğunu zaten biliyoruz. Bu yüzden $t_c$ değeri $\hat\sigma_0$ ile bölünmelidir ([Pope, 1976][pope-1976]). Ama ortada bir outlier varsa $\hat\sigma_0$ değerini kendisi büyütmüştür ve onun arkasına saklanır. Daha iyi bir karşılaştırma, *öteki* ölçülerin vereceği varyans faktörünü kullanır. Bu, yeni bir dengeleme yapmadan hesaplanabilir. Bütün hataların varyansının 1 olduğu ve birbirinden bağımsız sayıldığı birimlerde (4.7 kısmı) residual vektörü $f$ boyutlu bir uzaydadır ve
uzunluğunun karesi $\Omega=f\hat\sigma_0^2$ olur. $t_c$ değeri, residual'ların varyansı 1 olan doğrusal bir fonksiyonudur. Yani residual vektörünün bu uzayın *bir* yönündeki koordinatıdır. Öteki $f-1$ koordinat ondan bağımsızdır ve karelerinin toplamı $\Omega-t_c^2$ eder. Dolayısıyla doğru büyüklük şudur:

```math
T_c=\frac{t_c}{\sqrt{(\Omega-t_c^2)/(f-1)}} . \tag{22.18}
```

Outlier yoksa $T_c$, standart normal bir sayının, ondan bağımsız ve $f-1$ serbestlik dereceli bir kareler ortalamasının köküne bölümüdür. **Student dağılımının** tanımı budur. Bağımsız ölçülerde $\Omega-t_c^2$, bu ölçü olmadan yapılan dengelemenin ağırlıklı kareler toplamına tam olarak eşittir (alıştırma 22.6).

Student dağılımının kuyrukları normal dağılımınkinden daha ağırdır. 8 serbestlik derecesinde, bin durumda bir kez aşılan değer 3.29 değil 5.04'tür. Tek bir sınırla çalışabilmek için $T$ değerini, olasılığı onunki kadar düşük olan normal $u$ değerine çeviriyoruz. $\nu$ serbestlik dereceli Student dağılımının yoğunluğu $(1+T^2/\nu)^{-(\nu+1)/2}$ ile orantılıdır. Bunu $e^{-u^2/2}$ ile karşılaştırmak, büyük $\nu$ için $u^2\approx\nu\ln(1+T^2/\nu)$ olduğunu düşündürür. Küçük bir düzeltmeyle bu yaklaşık formülün hatası yüzde bir kadardır, $\nu=3$ için ise yüzde iki ([Wallace, 1959][wallace-1959]; [Brophy, 1987][brophy-1987]):

```math
u=\frac{8\nu+1}{8\nu+3}\,\sqrt{\nu\,\ln\!\left(1+\frac{T^2}{\nu}\right)} . \tag{22.19}
```

**Arama.** Bütün bazların bütün bileşenleri için $u$ hesaplanır. En büyüğü sınırı (3.29, binde bir) aşıyorsa ve ağ bu baz olmadan da bağlı kalıyorsa, baz dışarıda bırakılır ve dengeleme yinelenir. Değer sayısı arttıkça yanlış alarm olasılığı büyür: Test edilen 100 bileşen için bu yaklaşık yüzde $100/1000=10$ olur. Outlier bir *şüphedir*. Bir bazı atmadan önce nedeni ölçü defterinde aranır: anten yüksekliği, noktanın
adı, epok sayısı, ambiguity'ler.

**Aramanın sınırları:**

* *Bir noktaya iki yol.* Bir istasyon eşit doğrulukta iki bazla bağlıysa ve biri yanlışsa, ikisi de ters işaretli aynı residual'ı alır. Test bir şeyin yanlış olduğunu görür, ama hangisi olduğunu göremez. Üç bazla karar verebilir. Bu yüzden 0.5 redundancy sayısı iyi bir değer değil, ancak kabul edilebilir bir değerdir.
* *Maskeleme.* 14.7 kısmındaki slip'ler gibi, iki yanlış baz birbirini gizleyebilir. Bir istasyonun anten yüksekliği bir oturumda yanlışsa ve bu oturumun üç bazı o istasyona gidiyorsa, üçü de aynı şekilde yanlıştır ve doğru olanları yenebilir.
* *Küçük redundancy.* $f\le3$ ise güvenilir bir karar hiç verilemez.
* *Bulunabilen en küçük hata* (4.43), gerçek standart sapması $\hat\sigma_0\sigma$ olan bir baz bileşeni için yaklaşık $4.1 \hat\sigma_0\sigma/\sqrt r$ kadardır ([Baarda, 1968][baarda-1968]). $\hat\sigma_0\sigma=5$ mm ve $r=0.5$ için bu 29 mm eder. Daha küçük hatalar ağda kalır; bunun tersini ileri sürmemeliyiz.

## 22.9 Hata elipsleri

Doğu ve kuzeyin standart sapmaları her şeyi anlatmaz, çünkü ikisinin hataları korelasyonludur ([Ghilani, 2017][ghilani-2017], 19. bölüm). Bir nokta en kötü hangi yönde bilinir? Azimutu $\alpha$ olan birim vektörü alalım; bu, (doğu, kuzey) düzeninde $(\sin\alpha,\cos\alpha)$ vektörüdür. Bu yöndeki varyans şudur:

```math
\begin{aligned}
\sigma^2(\alpha)&=\sigma_e^2\sin^2\alpha+\sigma_n^2\cos^2\alpha+2\sigma_{en}\sin\alpha\cos\alpha\\
&=\frac{\sigma_e^2+\sigma_n^2}{2}+\frac{\sigma_n^2-\sigma_e^2}{2}\cos2\alpha+\sigma_{en}\sin2\alpha .
\end{aligned} \tag{22.20}
```

Son iki terim, genliği $h=\sqrt{\frac14(\sigma_n^2-\sigma_e^2)^2+\sigma_{en}^2}$ olan bir kosinüstür. En büyük ve en küçük varyans şunlardır:

```math
\sigma_{\max,\min}^2=\frac{\sigma_e^2+\sigma_n^2}{2}\pm h,\qquad \tan2\alpha_{\max}=\frac{2\sigma_{en}}{\sigma_n^2-\sigma_e^2} . \tag{22.21}
```

($2\alpha$ açısının çeyreği, payın ve paydanın işaretlerinden bulunur.) İki yön birbirine diktir. $\sigma_{\max}^2$ ve $\sigma_{\min}^2$, doğu ve kuzeyin $\mathbf C$ kovaryans matrisinin *özdeğerleridir*, yönler de onun özvektörleridir. Bu eksenler boyunca hatalar korelasyonsuzdur.

**Elipsin içinde ne var.** $p$ ve $q$, iki eksen boyunca hatalar olsun. Normal dağılımda yoğunluk yalnızca $p^2/\sigma_{\max}^2+q^2/\sigma_{\min}^2$ değerine bağlıdır. Eşit yoğunluk çizgileri, yarı eksenleri $k\sigma_{\max}$ ve $k\sigma_{\min}$ olan elipslerdir. İçeride olma olasılığı, iki eksen varyansı 1 olacak biçimde ölçeklenip kutupsal koordinatlarda integral alınarak bulunur:

```math
\Pr(k)=\int_0^{2\pi}\!\!\int_0^k\frac{1}{2\pi}\,e^{-r^2/2}\,r\,dr\,d\theta=1-e^{-k^2/2},\qquad k=\sqrt{-2\ln(1-\Pr)} . \tag{22.22}
```

| | $k$ | olasılık |
|---|---|---|
| standart elips | 1 | %39 |
| | 2 | %86 |
| %95 elipsi | 2.45 | %95 |
| | 3 | %99 |

![Bir noktanın simüle hataları, standart elips ve %95 elipsi](figures/ch22-ellipse.svg)

*Şekil 22.2. $\sigma_e=3$ mm, $\sigma_n=5$ mm ve 0.6 korelasyon için bir noktanın 1000 simüle hatası. Standart elips bunların %39'unu, büyük elips %95'ini içerir. Kesikli çizgi: büyük eksen.*

Standart elips hataların yalnızca %39'unu içerir, tek bir büyüklükten bilinen %68'ini değil. Nedeni, iki koordinatın aynı anda iyi olmasının gerekmesidir. Doğrulukları karşılaştıran, hangi elipsten söz edildiğini bilmelidir.

**Kestirilmiş varyans faktörüyle.** Buraya kadar kovaryansın bilindiği varsayıldı. Oysa onu $\hat\sigma_0^2$ ile ölçekledik; redundancy, yani $f$ küçükse bu değerin kendisi belirsizdir. Faktör rastlantıyla fazla küçük çıkmışsa elips de fazla küçük olur. Bunu hesaba katmak için *dışarıda* olma olasılığının, $\hat\sigma_0^2$ değerinin alabileceği bütün değerler üzerinden ortalamasını alıyoruz. Gerçek faktör $\sigma_0^2$ olsun. Çizdiğimiz yarı eksenler, ölçeklenmemiş standart sapmaların $k\sigma_0$ katı değil $k\hat\sigma_0$ katıdır; bu yüzden (22.22)'ye göre, verilen bir $\hat\sigma_0^2$ için dışarıda olma olasılığı $e^{-k^2\hat\sigma_0^2/(2\sigma_0^2)}$ olur. (Koordinatların hataları $\hat\sigma_0^2$ değerine bağlı değildir, çünkü dengelenmiş değerlerle residual'lar korelasyonsuzdur.) $X=f\hat\sigma_0^2/\sigma_0^2$ ise $f$ serbestlik dereceli ki-kare dağılımına uyar (22.6 kısmı).

Bize bir $t<0$ sayısı için $e^{tX}$ ifadesinin ortalaması gerekiyor. Tek bir standart normal $z$ değişkeninin karesi için bu ortalama şudur:

```math
E\bigl(e^{tz^2}\bigr)=\int_{-\infty}^{\infty}\frac{1}{\sqrt{2\pi}}\,e^{-(1-2t)z^2/2}\,dz=(1-2t)^{-1/2},
```

çünkü integrali alınan ifade, bu çarpan dışında, varyansı $1/(1-2t)$ olan normal dağılımın yoğunluğudur. $X$ birbirinden bağımsız $f$ karenin toplamıdır, bu yüzden ortalamaları çarpılır ve $(1-2t)^{-f/2}$ elde edilir. $t=-k^2/(2f)$ ile:

```math
1-\Pr=\Big(1+\frac{k^2}{f}\Big)^{-f/2}\qquad\Rightarrow\qquad k=\sqrt{f\,\big((1-\Pr)^{-2/f}-1\big)} . \tag{22.23}
```

**F dağılımı**, birbirinden bağımsız kestirilmiş iki varyansın oranının dağılımıdır; burada serbestlik dereceleri 2 ve $f$ olur ([Koch, 1999][koch-1999]). $k^2/2$ bu dağılımın kuantilidir: $k^2=2F_{2,f}$. %95 için $k$ çarpanı $f=3$ ile 4.37, $f=9$ ile 2.92, $f=30$ ile 2.58 olur ve büyük $f$ için (22.22)'nin 2.45 değerine yaklaşır. $f=3$ iken 2.45 kullanan, hataların yalnızca %81'ini içeren bir elips çizer.

## 22.10 Eksiksiz bir örnek

Beş istasyon, her birinde dört baz olan üç oturum var; her oturumda ağaç başka. Bazları hesaplayan program 1, 1 ve 3 mm (doğu, kuzey, yukarı) standart sapma bildiriyor. Gerçek hatalar 2.5 kat daha büyük. İkinci oturumda C'deki anten yüksekliği deftere 5 cm küçük yazılmış, bu yüzden bu oturum C nokta işaretini 5 cm fazla yüksekte gösteriyor. A istasyonu biliniyor.

```python
names = ["A", "B", "C", "D", "E"]
true = {"A": (0, 0, 0), "B": (9000, 2000, 30), "C": (4000, 8000, -12), "D": (12000, 9000, 55), "E": (-5000, 6000, 8)}
true = {k: np.array(v, dtype=float) for k, v in true.items()}                          # east, north, up [m]
sessions = ["AB AC BD AE", "AB BD DC AE", "AC CD BC CE"]                                # one tree per session
claimed = np.array([0.001, 0.001, 0.003])                                              # standard deviations [m]
rng = np.random.default_rng(7)
edges, vectors = [], []
for number, session in enumerate(sessions):
    for a, b in session.split():
        y = true[b] - true[a] + 2.5 * claimed * rng.normal(size=3)
        if number == 1:                                      # wrong antenna height at C
            y[2] += 0.05 * ((b == "C") - (a == "C"))
        edges.append((a, b))
        vectors.append(y)


def adjust(edges, vectors, fixed=None):
    """Network adjustment; returns coordinates, covariance (not scaled), residuals, test values, redundancy."""
    n, W = len(names), np.diag(1 / claimed**2)
    N, rhs = np.zeros((3 * n, 3 * n)), np.zeros(3 * n)
    for (a, b), y in zip(edges, vectors):                    # rule (22.3)
        i, j = 3 * names.index(a), 3 * names.index(b)
        for p, sp in ((i, -1), (j, 1)):
            rhs[p:p + 3] += sp * W @ y
            for r, sr in ((i, -1), (j, 1)):
                N[p:p + 3, r:r + 3] += sp * sr * W
    Q = np.zeros_like(N)
    if fixed:                                                # its coordinates are zero here
        keep = np.array([k for k in range(3 * n) if k // 3 != names.index(fixed)])
        Q[np.ix_(keep, keep)] = np.linalg.inv(N[np.ix_(keep, keep)])
    else:                                                    # inner constraints (22.6)
        G = np.tile(np.eye(3), n) / np.sqrt(n)
        s = np.trace(N) / len(N)
        Q = np.linalg.inv(N + s * G.T @ G) - G.T @ G / s
    x = (Q @ rhs).reshape(n, 3)
    v, t, red = [], [], []
    for (a, b), y in zip(edges, vectors):
        i, j = 3 * names.index(a), 3 * names.index(b)
        v.append(y - (x[j // 3] - x[i // 3]))
        qy = Q[i:i + 3, i:i + 3] + Q[j:j + 3, j:j + 3] - Q[i:i + 3, j:j + 3] - Q[j:j + 3, i:i + 3]
        qv = np.diag(claimed**2) - qy                        # (22.16)
        t.append(v[-1] / np.sqrt(np.maximum(np.diag(qv), 1e-12)))
        red.append(np.trace(qv @ W) / 3)
    return x, Q, np.array(v), np.array(t), np.array(red)


def student_as_normal(t, nu):
    return (8 * nu + 1) / (8 * nu + 3) * np.sqrt(nu * np.log1p(t**2 / nu))


used = list(range(12))
while True:
    e, y = [edges[k] for k in used], [vectors[k] for k in used]
    x, Q, v, t, red = adjust(e, y, fixed="A")
    f = 3 * (len(used) - 4)
    omega = np.sum((v / claimed)**2)
    T = np.abs(t) / np.sqrt((omega - t**2) / (f - 1))        # (22.18)
    u = student_as_normal(T, f - 1).max(axis=1)              # (22.19)
    print(f"{len(used)} baselines, f = {f}, variance factor {omega / f:.1f} "
          f"(95 %: {chi2_factor(-1.96, f):.2f} to {chi2_factor(1.96, f):.2f}), sum of 3 r = {3 * red.sum():.1f}")
    for (a, b), k, vi, ui, ri in zip(e, used, v, u, red):
        print(f"   {a}{b} session {k // 4 + 1}: residual {' '.join(f'{1e3 * c:6.1f}' for c in vi)} mm, test {ui:4.1f}, redundancy {ri:.2f}")
    worst = int(u.argmax())
    if u[worst] < 3.29:
        break
    print(f"   -> {''.join(e[worst])} of session {used[worst] // 4 + 1} is left out")
    used.pop(worst)

s0 = np.sqrt(omega / f)
print("station  error E    N    U [mm]     sigma E    N    U [mm]")
for i, name in enumerate(names[1:], start=1):
    err, sig = 1e3 * (x[i] - true[name]), 1e3 * s0 * np.sqrt(np.diag(Q)[3 * i:3 * i + 3])
    print(f"   {name}    {err[0]:6.1f} {err[1]:4.1f} {err[2]:4.1f}         {sig[0]:6.1f} {sig[1]:4.1f} {sig[2]:4.1f}")
```

```text
12 baselines, f = 24, variance factor 9.3 (95 %: 0.52 to 1.64), sum of 3 r = 24.0
   AB session 1: residual   -0.8    1.3    2.7 mm, test  0.5, redundancy 0.68
   AC session 1: residual   -1.3    0.6   -2.4 mm, test  0.5, redundancy 0.73
   BD session 1: residual   -0.3    3.1    7.1 mm, test  1.2, redundancy 0.67
   AE session 1: residual    0.1    1.6    4.8 mm, test  0.6, redundancy 0.64
   AB session 2: residual   -0.5   -1.8    4.6 mm, test  0.7, redundancy 0.68
   BD session 2: residual    1.2   -3.6    7.3 mm, test  1.4, redundancy 0.67
   DC session 2: residual   -2.6   -1.9   25.7 mm, test  3.9, redundancy 0.67
   AE session 2: residual    1.1   -2.8    4.2 mm, test  1.1, redundancy 0.64
   AC session 3: residual    1.3    1.2  -13.8 mm, test  1.8, redundancy 0.73
   CD session 3: residual   -3.5   -1.5   11.3 mm, test  1.5, redundancy 0.67
   BC session 3: residual   -2.2   -0.1   -7.1 mm, test  0.9, redundancy 0.68
   CE session 3: residual   -1.2    1.3   -9.0 mm, test  1.3, redundancy 0.55
   -> DC of session 2 is left out
11 baselines, f = 21, variance factor 4.7 (95 %: 0.49 to 1.69), sum of 3 r = 21.0
   AB session 1: residual   -0.4    1.6   -0.8 mm, test  0.9, redundancy 0.67
   AC session 1: residual   -1.6    0.4    0.2 mm, test  0.8, redundancy 0.72
   BD session 1: residual    0.3    3.6    0.5 mm, test  2.2, redundancy 0.63
   AE session 1: residual    0.1    1.5    5.7 mm, test  1.1, redundancy 0.64
   AB session 2: residual   -0.1   -1.5    1.1 mm, test  0.8, redundancy 0.67
   BD session 2: residual    1.9   -3.1    0.8 mm, test  1.8, redundancy 0.63
   AE session 2: residual    1.0   -2.9    5.0 mm, test  1.7, redundancy 0.64
   AC session 3: residual    1.0    1.0  -11.2 mm, test  2.1, redundancy 0.72
   CD session 3: residual   -2.2   -0.5   -1.3 mm, test  1.4, redundancy 0.51
   BC session 3: residual   -2.8   -0.5   -1.0 mm, test  1.6, redundancy 0.64
   CE session 3: residual   -1.1    1.4  -10.7 mm, test  2.3, redundancy 0.54
station  error E    N    U [mm]     sigma E    N    U [mm]
   B       0.4 -0.8 -1.3            1.2  1.2  3.7
   C      -0.7 -1.5 -7.6            1.1  1.1  3.4
   D       0.2 -1.1 -5.5            1.6  1.6  4.9
   E      -1.6 -0.3 -3.0            1.3  1.3  3.9
```

Çıktıdan ne öğreniyoruz?

* İlk varyans faktörü 9.3'tür, sınırların çok üzerindedir. Aynı anda iki nedeni vardır: Bütün hatalar 2.5 kat büyüktür (yalnız bu, yaklaşık $2.5^2=6$ verir) ve bir baz yanlıştır.
* 50 mm'lik yanlış yükseklik DC bazında 26 mm residual bırakır, çünkü yalnızca $r=0.67$ kadarlık payı görünür olur (33 mm) ve gürültü rastlantıyla ters işaretlidir. Hata, komşu AC, CD, BC ve CE bazlarının residual'larını da çeker.
* 3.29'u aşan tek test değeri DC bazınınkidir. Oturum bulunmuştur, gerisini ölçü defteri söyleyecektir: 1.532 yerine 1.482.
* Bundan sonra varyans faktörü 4.7'dir; 21 serbestlik derecesi için 6 dolayında beklenen değerlerin arasındadır. 1 *değildir*, olmamalıdır da: Bildirilen doğruluklar hâlâ fazla iyimserdir. Ölçeklenmiş standart sapmalar gerçek hatalarla aynı büyüklüktedir.
* (4.43)'e göre yükseklikte bulunabilen en küçük hata yaklaşık $4.1\cdot7.5/\sqrt{0.67}=38$ mm'dir. Yanlışlığın 2 cm olmaması şanstı (alıştırma 22.7).

İkisini de denetlemek için aynı veriyi bir de yazılımla işliyoruz:

```python
from pygnsslab.coords import enu_rotation, geodetic_to_ecef
from pygnsslab.positioning.adjustment import Baseline, adjust_network

lat, lon = np.radians(41.0), np.radians(29.0)
E = enu_rotation(lat, lon)
origin = np.array(geodetic_to_ecef(lat, lon, 100.0), dtype=float)
baselines = [Baseline(a, b, E.T @ y, E.T @ np.diag(claimed**2) @ E) for (a, b), y in zip(edges, vectors)]
net = adjust_network(baselines, fixed={"A": origin}, remove_outliers=True)
print("left out:", net.info["left_out"], f" variance factor {net.variance_factor:.2f} (here {omega / f:.2f})")
difference = max(np.abs(E @ (net.coordinates(k) - origin) - x[i]).max() for i, k in enumerate(names))
print("largest difference of the coordinates below 0.01 mm:", difference < 1e-5)
a, b, azimuth = net.ellipse("D")
k = np.sqrt(f * (0.05 ** (-2 / f) - 1))
print(f"95 % ellipse of D: half-axes {1e3 * a:.1f} and {1e3 * b:.1f} mm; from (22.23) with k = {k:.2f}: {1e3 * s0 * k * np.sqrt(Q[9, 9]):.1f} mm")
```

```text
left out: ['D - C']  variance factor 4.66 (here 4.66)
largest difference of the coordinates below 0.01 mm: True
95 % ellipse of D: half-axes 4.3 and 4.3 mm; from (22.23) with k = 2.63: 4.3 mm
```

## 22.11 Ölçülmüş bir örnek

Depodaki `baselines` çalışması gerçek verilerle yapılmış bir test içerir: Avrupa sabit GNSS ağının kuzey İtalya'daki altı istasyonu, dörder saatlik altı oturum ve her oturumda başka bir ağaç oluşturan beş bağımsız baz. Bu, uzunlukları 23 ile 103 km arasında olan 30 baz eder. Bir istasyon (BOLG) sabit tutuldu, ötekilerin koordinatları aynı günün yayımlanmış koordinatlarıyla karşılaştırıldı. pygnsslab ile ölçülen sonuçlar:

| RMS | doğu | kuzey | yukarı |
|---|---|---|---|
| tek tek bazlar eksi yayımlanmış | 1.6 mm | 2.5 mm | 7.3 mm |
| dengelenmiş koordinatlar eksi yayımlanmış | 0.9 mm | 0.6 mm | 3.9 mm |

![Beş istasyonun dengelenmiş eksi yayımlanmış koordinatları ve standart sapmaları](figures/ch22-measured.svg)

*Şekil 22.3. pygnsslab ile ölçüldü: beş istasyonun dengelenmiş eksi yayımlanmış koordinatları; yanlarında dengelemenin, varyans faktörüyle ölçeklendikten sonraki standart sapmaları (bir standart sapma).*

Sonucu bu bölümün araçlarıyla okuyalım.

* Redundancy $3 (30-5)=75$ olur. Varyans faktörü 7.4'tür, 0.71 ile 1.34 sınırlarının çok dışındadır. Bazlar için bildirilen standart sapmalar $\sqrt{7.4}=2.7$ kat küçüktür. Bu, saatlerce süren hataların etkisidir.
* Bununla ölçeklendikten sonra, yayımlanmış koordinatlara göre farklar standart sapmaların 1.1 katıdır (RMS). Demek ki ölçeklenmiş belirsizliklere olduğu gibi güvenilebilir. Varyans faktörünün amacı budur.
* Tek tek bazların redundancy sayısı 0.76 ile 0.90 arasındadır. Her istasyona birkaç yoldan ulaşılır.
* Sonra bir baz doğu yönünde 5 cm bozuldu. Test yapılmazsa varyans faktörü 99'a çıkar ve doğu koordinatları 4.6 mm (RMS), bozulan bazın ucundaki istasyonunki ise 9 mm yanlış olur. 30 bazdan birindeki 5 cm'lik hatayı ötekiler zaten seyreltmiştir. Test yapılınca bozulan baz açık ara en büyük değeri alır ve dışarıda bırakılır. Hatalar yeniden 0.8, 0.6 ve 4.8 mm'ye döner.
* Test, bozulmamış ikinci bir bazı da çıkarır. Bu baz ötekilerden kuzey yönünde 7.5 mm ayrılır ve daha önce de en büyük değer onundu. 90 bileşen içinde bu büyüklükte bir değer rastlantı olabilir, bu oturumun gerçek bir sorunu da olabilir. Hangisi olduğunu test söyleyemez.

### Sonucu aktarmak: SINEX

Ağı başka ağlarla birleştirmek isteyen birine koordinat listesinden fazlası gerekir. **SINEX** formatı ([Rothacher ve Thaller, 2006][rothacher-thaller-2006]) sabit sütunlarda şunları içerir:

* alıcıları, antenleri ve anten yükseklikleriyle istasyonlar, çünkü hangi noktaya ait oldukları bilinmiyorsa koordinatları karşılaştırmanın değeri yoktur;
* kestirilen koordinatlar, referans epokları ve standart sapmalarıyla birlikte;
* *tam* kovaryans matrisi, genellikle alt üçgeni. Aynı sabit istasyondan belirlenen iki istasyon, onun hatasını ve ortak bazların hatalarını paylaşır. İstasyonlar arasındaki kovaryanslar olmasaydı bir birleştirme onları bağımsız sayar ve yanlış ağırlıklar verirdi;
* koşullar için bir kod (0: sabit tutuldu). Sabit tutulan istasyonun standart sapması sıfırdır, ama bu onun ne kadar iyi bilindiği hakkında hiçbir şey söylemez.

Bunlarla, dosyadaki koordinatlar bir sonraki dengelemenin ölçüleri olur: $\mathbf l=\hat{\mathbf x}$ ve $\mathbf R=\mathbf Q_{\hat x}$. Bütün analiz merkezlerinin günlük çözümleri böyle birleştirilir ([Kouba, 2015][kouba-2015], 7.1 kısmı).

## 22.12 Sık yapılan hatalar

* **Bir oturumun bütün bazlarını kullanmak.** Kâğıt üzerindeki redundancy denetim sağlamaz.
* **Anteni yerinde bırakmak** ve sonraki oturumu bağımsız bir yineleme saymak. Gürültü ve atmosfer yenidir, merkezleme ve yükseklik değildir.
* **Birkaç istasyonu denetlemeden sabitlemek.**
* **Olasılığı veya datumu farklı olan elipsleri karşılaştırmak.**
* **Varyans faktörü 1 olana kadar baz çıkarmak.** Sonuç, doğru bazların değil, birbiriyle uyuşan bazların ağıdır.
* **Baz programının standart sapmalarını** koordinatların doğruluğu diye vermek.
* (22.15) olmadan **kısa ve uzun bazları birlikte dengelemek.**

## Özet

* Baz, iki koordinat vektörünün farkını ölçer. Normal denklemlere katkısı, dört blokta $\pm\mathbf W_{ij}$ değeridir (22.3).
* Bazlar ağın konumunu serbest bırakır (rank eksikliği 3). Datumu tek bir sabit istasyon veya iç koşullar (22.6) sağlar; ağın biçimi değişmez. Daha çok sabit istasyon koşul demektir ve yanlış bir tanesi ağı bozar.
* Oturum başına $n$ istasyon varsa yalnızca $n-1$ baz bağımsızdır. Her oturumda başka bir ağaç kullanın.
* Varyans faktörü, bildirilen doğrulukların ne kadar iyimser olduğunu gösterir. Kovaryanslar onunla çarpılır. Rastlantı sınırları: (22.13).
* Bazlar, doğu, kuzey ve yukarı yönündeki standartlaştırılmış residual'larla, ötekilerin varyans faktörüne göre test edilir (22.18). En kötüsü dışarıda bırakılır; her seferinde yalnızca bir tane ve ancak nedeni arandıktan sonra.
* Yaklaşık $4 \hat\sigma_0\sigma/\sqrt r$ değerinden küçük bir hata bulunamaz.
* Hata elipsinin yarı eksenleri, kovaryans matrisinin özdeğerlerinin karekökleri çarpı $k$ değeridir; $k=1$ hataların %39'unu, $k=2.45$ %95'ini içerir. Kovaryans, az sayıda fazla ölçüden gelen bir varyans faktörüyle ölçeklendiyse daha büyük bir $k$ gerekir (22.23).

## Alıştırmalar

**22.1** 22.2 kısmındaki üçgende BC bazının doğruluğu öteki ikisinden üç kat düşüktür ($\sigma_{BC}=3\sigma$). Kapanma hatası şimdi nasıl bölünür? Redundancy sayılarını hesaplayın.

**22.2** P istasyonu, sabit A ve B istasyonlarına birer bazla bağlıdır; ikisinde de yükseklik için $\sigma=4$ mm'dir. P için bulunan yükseklikler arasında 24 mm fark vardır. Dengelenmiş yüksekliği, standart sapmasını ve standartlaştırılmış residual'ları hesaplayın. Outlier var mıdır? Hangisidir?

**22.3** Yedi alıcı dört oturumda, hepsi aynı anda ölçüm yapıyor. Kaç bağımsız baz vardır? Bir sabit istasyonla redundancy nedir? Dikkatsiz bir kullanıcı bütün çiftlerden ne hesaplardı?

**22.4** Eşit ağırlıklı bir serbest ağda $n$ istasyonun her çifti, varyansı $q$ olan bağımsız bir bazla bağlıysa, her koordinatın varyansının $q (n-1)/n^2$ olduğunu gösterin. Bunu (22.8) ile karşılaştırın.

**22.5** Bir nokta için $\sigma_e=4$ mm, $\sigma_n=6$ mm ve $\sigma_{en}=10\ \mathrm{mm}^2$ veriliyor. Bu değerler kesin olarak biliniyorsa standart elipsin ve %95 elipsinin yarı eksenlerini ve azimutunu hesaplayın. Değerler $f=9$ fazla ölçüden gelen bir varyans faktörüyle ölçeklenmişse %95 elipsi ne kadar büyüktür?

**22.6** Bağımsız ölçüler için, $i$ ölçüsünü dışarıda bırakmanın ağırlıklı kareler toplamını $t_i^2$ kadar azalttığını kanıtlayın. İpucu: 14.6 kısmı, (14.14) ve (14.16) denklemleri.

**22.7** (Bilgisayar) 22.10 kısmındaki örneği 200 farklı rastgele sayı tohumu (seed) için yineleyin. Yanlış baz ne sıklıkta bulunuyor? İyi bir baz ne sıklıkta çıkarılıyor? Anten yüksekliği 2 cm yanlış olursa ne değişir?

**22.8** (Bilgisayar) Örnekte C'ye *bütün* oturumlarda yanlış bir yükseklik verin. Varyans faktörü ve testler ne söylüyor? C'nin yüksekliği nasıl görünüyor?

## Nerede kullanılıyor

* `positioning/adjustment.py`: `adjust_network`, (22.3)'ü, sabit istasyonları veya serbest ağı (22.6), varyans faktörünü (22.11), sınırları (22.13), redundancy'yi (22.16) ve 3.29 sınırıyla (22.17) ile (22.19) arasındaki testi uygular. Kovaryanslar, varyans faktörü 1'den büyükse onunla ölçeklenir. Daha küçük bir faktör onları küçültmez, çünkü küçük bir ağda bu rastlantıyla olur. Residual'lar dengelenmiş eksi ölçülmüş olarak verilir; bu, kitaptaki işaretin tersidir.
* `relative_error` ve `constant_error`, (22.15)'teki $b$ ve $a$ değerleridir.
* `remove_outliers=True`, üçten fazla serbestlik derecesi kaldığı ve bütün istasyonlar bağlı olduğu sürece bazları birer birer dışarıda bırakır. Redundancy sayısı 0.05'in altında olan baz test edilmez.
* `NetworkAdjustment.ellipse`, (22.21)'i özdeğerlerle ve (22.23)'ü hesaplar. Varyans faktörü 1'in altında olup uygulanmadığında elips gerekenden büyüktür.
* `loop_misclosures`, 22.3 kısmındaki üçgenleri verir.
* `Baseline.from_solution`, vektörü ve kovaryansı baz hesap motorundan alır. Bir oturumun bazları arasındaki korelasyonları dengeleme bilmez. Bağımsız olanları kullanıcı seçmelidir.
* `io/sinex.py`: `write_sinex` ve `read_sinex_covariance`, 22.11 kısmındaki aktarım.
* Komut satırı: `pygnsslab relative ... --save-baseline net.csv` ve `pygnsslab adjust net.csv`; SINEX için `--out net.snx --epoch ...` eklenir.

## Okuma önerileri

* [Ghilani (2017)][ghilani-2017]: dengeleme hesabı; 17. bölüm GNSS bazlarından kurulan ağları ele alır.
* [Baarda (1968)][baarda-1968]: jeodezik ağlarda test ve güvenilirlik.
* [Pope (1976)][pope-1976]: residual'ların kestirilmiş bir varyans faktörüyle test edilmesi.
* [Koch (1999)][koch-1999]: hipotez testleri, dağılımlar ve serbest ağlar.
* [Wilson ve Hilferty (1931)][wilson-hilferty-1931], [Wallace (1959)][wallace-1959], [Brophy (1987)][brophy-1987]: dağılımlar için yaklaşık formüller.

[baarda-1968]: appendix-e-bibliography.md#baarda-1968
[brophy-1987]: appendix-e-bibliography.md#brophy-1987
[eckl-2001]: appendix-e-bibliography.md#eckl-2001
[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[koch-1999]: appendix-e-bibliography.md#koch-1999
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[pope-1976]: appendix-e-bibliography.md#pope-1976
[rothacher-thaller-2006]: appendix-e-bibliography.md#rothacher-thaller-2006
[wallace-1959]: appendix-e-bibliography.md#wallace-1959
[wilson-hilferty-1931]: appendix-e-bibliography.md#wilson-hilferty-1931
