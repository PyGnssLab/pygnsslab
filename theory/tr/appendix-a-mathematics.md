# A. Matematik araçları

Bu ek, kitabın kullandığı ve çoğu insanın okuldan hatırladığının ötesine geçen matematiği içerir. Bir matematik dersi değildir. Her araç için neye yaradığını söyler, nereden geldiğini
gösterir ve kâğıt üzerinde yapabileceğiniz küçük bir örnek verir.

Baştan sona okuyabilir ya da bir bölüm buraya gönderdiğinde açıp bakabilirsiniz. 1 ile 3 arasındaki bölümler için A.1 ile A.11 ve A.13 ile A.15 arasındaki kısımlar gerekir; 4. bölümden başlayarak geri kalanlar da kullanılır. Sonda, kendinizi sınayabileceğiniz sorular ve yanıtları var.

## A.1 Harfler, toplamlar ve açılar

### Yunan harfleri

Bilim insanlarına harfler çabucak yetmez olur. Kitapta şu Yunan harfleri geçer:

| harf | adı | harf | adı | harf | adı |
|---|---|---|---|---|---|
| $\alpha$ | alfa | $\lambda, \Lambda$ | lambda | $\tau$ | tau |
| $\beta$ | beta | $\mu$ | mü | $\varphi, \phi, \Phi$ | fi |
| $\gamma$ | gama | $\nu$ | nü | $\chi$ | ki |
| $\delta, \Delta$ | delta | $\pi, \Pi$ | pi | $\psi$ | psi |
| $\varepsilon, \epsilon$ | epsilon | $\rho$ | ro | $\omega, \Omega$ | omega |
| $\theta$ | teta | $\sigma, \Sigma$ | sigma | $\nabla$ | nabla (Yunan harfi değildir) |

$\Delta x$ tek bir simgedir, "$x$'teki bir değişim" demektir; bir çarpım değildir.

### Toplamlar ve çarpımlar

Büyük sigma "topla" demektir: altındaki indis alt sınırdan üst sınıra kadar gider.

```math
\sum_{i=1}^{4} x_i = x_1 + x_2 + x_3 + x_4, \qquad \prod_{i=1}^{3} p_i = p_1\,p_2\,p_3 . \tag{A.1}
```

İndise bağlı olmayan bir çarpan toplamın dışına alınabilir, toplamların toplamı da ayrılabilir: $\sum (a x_i + y_i) = a\sum x_i + \sum y_i$. Karelerin toplamı, toplamın karesi değildir.

### Radyan cinsinden açılar

**Radyan** cinsinden açı, yay uzunluğunun yarıçapa bölümüdür. Tam daire $2\pi$ eder, dolayısıyla:

```math
1\ \text{rad} = \frac{180^\circ}{\pi} = 57.296^\circ = 206\,265'' . \tag{A.2}
```

($1^\circ = 60' = 3600''$; yay saniyesinin binde birine mas denir.) Radyanın iki üstünlüğü vardır. Yay, başka bir çarpan olmadan açı çarpı yarıçaptır: Dünya üzerinde bir yay saniyesi $6\thinspace 371\thinspace 000/206\thinspace 265 = 30.9$ m eder. Küçük açılar için de şunlar geçerlidir:

```math
\sin\theta \approx \theta, \qquad \tan\theta\approx\theta, \qquad \cos\theta\approx 1-\tfrac{\theta^2}{2} . \tag{A.3}
```

$1^\circ = 0.017453$ rad için sinüs 0.017452'dir. Diferansiyel ve integral hesabın bütün formülleri yalnız radyanla geçerlidir; Python'un bütün fonksiyonları da radyan bekler.

$\mathrm{atan2}(y, x)$ fonksiyonu, $(x, y)$ noktasının x ekseninden ölçülen açısını $-\pi$ ile $\pi$ aralığında verir. $y/x$ oranının olağan arktanjantı $(1, 1)$ ile $(-1, -1)$ noktalarını birbirinden ayıramaz.

### Üstel fonksiyon ve logaritma

$e = 2.71828$ olmak üzere $e^x$ ($\exp x$ diye de yazılır), türevi kendisine eşit olan fonksiyondur. $\ln$ onun tersidir: $\ln e^x = x$. Kurallar $e^{a+b} = e^ae^b$ ve $\ln(ab) = \ln a+\ln b$ biçimindedir. Küçük $x$ için $e^x\approx1+x$ ve $\ln(1+x)\approx x$ olur.

## A.2 Vektörler

**Vektör**, sütun olarak yazılan bir sayı listesidir. Uzaydaki bir konum üç bileşenli bir vektördür; 1000 ölçünün listesi de 1000 bileşenli bir vektördür. Aynı uzunluktaki vektörler bileşen bileşen toplanır; bir sayı ise her bileşeni çarpar:

```math
\begin{pmatrix}3\\4\\0\end{pmatrix} + 2\begin{pmatrix}1\\0\\-1\end{pmatrix} = \begin{pmatrix}5\\4\\-2\end{pmatrix} .
```

*A'dan B'ye* giden vektör, B'nin konumu eksi A'nın konumudur.

### Uzunluk ve skaler çarpım

**Uzunluk**, uzayda iki kez uygulanan Pisagor teoreminden çıkar:

```math
\lVert\mathbf a\rVert = \sqrt{a_1^2+a_2^2+a_3^2} . \tag{A.4}
```

$(3, 4, 0)$ vektörünün uzunluğu 5'tir. Uzunluğuna bölünen bir vektöre **birim vektör** denir. Uzunluğu birdir ve bir doğrultuyu gösterir: $(0.6, 0.8, 0)$.

İki vektörün **skaler çarpımı** (dot product, iç çarpım) bir sayıdır:

```math
\mathbf a\cdot\mathbf b = a_1b_1+a_2b_2+a_3b_3 . \tag{A.5}
```

Anlamı kosinüs teoreminden gelir. Kenarları $\mathbf a$, $\mathbf b$ ve $\mathbf a-\mathbf b$, $\mathbf a$ ile $\mathbf b$ arasındaki açısı $\gamma$ olan üçgen için bu teorem $\lVert\mathbf a-\mathbf b\rVert^2 = \lVert\mathbf a\rVert^2+\lVert\mathbf b\rVert^2-2\lVert\mathbf a\rVert\lVert\mathbf b\rVert\cos\gamma$ der. Sol tarafı bileşenlerle hesaplarsak $\lVert\mathbf a\rVert^2+\lVert\mathbf b\rVert^2-2\mathbf a\cdot\mathbf b$ elde ederiz. İkisini karşılaştırınca şu çıkar:

```math
\mathbf a\cdot\mathbf b = \lVert\mathbf a\rVert\,\lVert\mathbf b\rVert\cos\gamma . \tag{A.6}
```

Bunu üç biçimde kullanırız. Skaler çarpımı sıfır olan iki vektör birbirine diktir. İki doğrultu arasındaki açı $\cos\gamma$'dan bulunur. $\mathbf u$ bir birim vektörse $\mathbf a\cdot\mathbf u$, **$\mathbf a$'nın $\mathbf u$ doğrultusundaki bileşenidir**, yani o doğrultuya düşen gölgesinin uzunluğudur. Alıcı $\mathbf a$ kadar hareket eder ve uydu $\mathbf u$ doğrultusunda bulunursa, uyduya olan uzaklık $\mathbf a\cdot\mathbf u$ kadar kısalır.

### Vektörel çarpım

**Vektörel çarpım** (cross product) yalnız üç boyutta vardır. Sonucu bir vektördür:

```math
\mathbf a\times\mathbf b = \begin{pmatrix}a_2b_3-a_3b_2\\a_3b_1-a_1b_3\\a_1b_2-a_2b_1\end{pmatrix} . \tag{A.7}
```

İki çarpana da diktir. Bunu skaler çarpımla kontrol edebilirsiniz: $a_1(a_2b_3-a_3b_2)+a_2(a_3b_1-a_1b_3)+a_3(a_1b_2-a_2b_1) = 0$, çünkü her terim ters işaretlerle iki kez geçer. Uzunluğu $\lVert\mathbf a\rVert\lVert\mathbf b\rVert\sin\gamma$, yani iki vektörün oluşturduğu paralelkenarın alanıdır. Yönü sağ
eli izler: başparmak $\mathbf a$, işaret parmağı $\mathbf b$, orta parmak çarpım yönündedir. Sıra değişince işaret de değişir. Örnek: $(1, 0, 0)\times(0, 1, 0) = (0, 0, 1)$, doğu çarpı kuzey yukarıdır.

## A.3 Matrisler

**Matris**, dikdörtgen biçiminde bir sayı tablosudur. $m$ satırlı ve $n$ sütunlu $\mathbf A$ bir $m\times n$ matristir; $a_{ij}$, $i$ satırında ve $j$ sütunundaki elemandır. Matris, $n$ bileşenli bir vektörden $m$ bileşenli bir vektör yapan bir makinedir:

```math
(\mathbf A\mathbf x)_i = \sum_{j=1}^{n}a_{ij}x_j . \tag{A.8}
```

Sonucun her bileşeni, bir satırın $\mathbf x$ ile skaler çarpımıdır. Örnek:

```math
\begin{pmatrix}1&2\\0&1\\3&-1\end{pmatrix}\begin{pmatrix}4\\5\end{pmatrix} = \begin{pmatrix}14\\5\\7\end{pmatrix} .
```

Aynı şeyi görmenin ikinci bir yolu daha var: sonuç, sütunların bir karışımıdır; burada birinci sütunun 4 katı artı ikincinin 5 katı. İki bakış da yararlıdır.

**Neden matris?** 1000 doğrusal denklemden oluşan bir sistem $\mathbf A\mathbf x = \mathbf y$ olur, tek bir kısa satır. Birkaç kurala uyarsak matrislerle sayılarla olduğu gibi hesap yapabiliriz.

**Çarpım.** $\mathbf A\mathbf B$, önce $\mathbf B$'yi, sonra $\mathbf A$'yı uygulayan makinedir. $(i, j)$ elemanı, $\mathbf A$'nın $i$ satırı ile $\mathbf B$'nin $j$ sütununun skaler çarpımıdır. $\mathbf A$'nın sütun sayısı, $\mathbf B$'nin satır sayısına eşit olmalıdır. Genelde $\mathbf A\mathbf B\ne\mathbf B\mathbf A$ olur: önce sağa dönüp sonra on adım yürümek, önce yürümekle aynı şey değildir.

**Devrik.** $\mathbf A^\top$ matrisinin sütunları, $\mathbf A$'nın satırlarıdır. Bununla skaler çarpım $\mathbf a^\top\mathbf b$ diye yazılır. Çarpımlarda sıra tersine döner:

```math
(\mathbf A\mathbf B)^\top = \mathbf B^\top\mathbf A^\top . \tag{A.9}
```

Nedeni şudur: sol tarafın $(i,j)$ elemanı, $\mathbf A$'nın $j$ satırı çarpı $\mathbf B$'nin $i$ sütunudur; bu da $\mathbf B^\top$'nin $i$ satırı çarpı $\mathbf A^\top$'nin $j$ sütunudur. $\mathbf A^\top=\mathbf A$ olan matrise **simetrik** denir. $\mathbf A^\top\mathbf A$ her zaman simetriktir.

**Birim matris.** $\mathbf I$'nın köşegeninde birler, başka her yerinde sıfırlar vardır. Hiçbir şeyi değiştirmez: $\mathbf I\mathbf x=\mathbf x$.

**İz.** Kare bir matrisin köşegen elemanlarının toplamıdır: $\mathrm{tr}(\mathbf A)=\sum a_{ii}$. Önemli bir kurala göre iz altında çarpanların yeri değiştirilebilir, $\mathrm{tr}(\mathbf A\mathbf B) = \mathrm{tr}(\mathbf B\mathbf A)$, çünkü ikisi de $\sum_{i,j}a_{ij}b_{ji}$ toplamıdır.

**Dış çarpım.** Sütun çarpı satır, yani $\mathbf a\mathbf b^\top$, elemanları $a_ib_j$ olan bir matristir. Aşağıdaki kovaryans matrisleri böyle çarpımların ortalamalarıdır.

## A.4 Doğrusal denklem sistemleri ve ters matris

### Yok etme

Üç bilinmeyenli üç denklem, bilinmeyenler birbiri ardına yok edilerek çözülür. Örnek:

```math
\begin{aligned}
2x + y + z &= 7\\
4x + 3y + z &= 13\\
2x + 2y + 3z &= 15
\end{aligned}
```

Birincinin 2 katını ikinciden, birinciyi de üçüncüden çıkarın: $y - z = -1$ ve $y + 2z = 8$. Bunları birbirinden çıkarın: $3z=9$. Şimdi geriye doğru gidin: $z=3$, $y=2$, $x=1$. Bilgisayar yüz bilinmeyen için de tam olarak bunu yapar; $n$ bilinmeyen için yaklaşık $n^3/3$ çarpma gerekir.

### Ters matris

Kare bir matrisin **tersi** $\mathbf A^{-1}$, $\mathbf A$'nın yaptığını geri alan matristir: $\mathbf A^{-1}\mathbf A=\mathbf I$. Bununla $\mathbf A\mathbf x=\mathbf y$ sisteminin çözümü $\mathbf x=\mathbf A^{-1}\mathbf y$ olur. $2\times2$ matrisler için akılda tutmaya değer bir formül vardır:

```math
\begin{pmatrix}a&b\\c&d\end{pmatrix}^{-1} = \frac{1}{ad-bc}\begin{pmatrix}d&-b\\-c&a\end{pmatrix} . \tag{A.10}
```

Kontrol etmek için çarpın. $ad-bc$ sayısına **determinant** denir. Geometrik olarak, matrisin alanları (üç boyutta hacimleri) kaç katına çıkardığını gösterir. Çarpımlar için $(\mathbf A\mathbf B)^{-1}=\mathbf B^{-1}\mathbf A^{-1}$ geçerlidir: önce ayakkabılar çıkarılır, sonra çoraplar.

Determinant sıfırsa ters matris yoktur. Matris **tekildir**: düzlemi bir doğruya bastırır ve bir noktanın düzlemin neresinden geldiğini kimse söyleyemez. Denklemler için bu, birinin ötekilerin bir birleşimi olduğu ve yeni bilgi içermediği anlamına gelir. Gerçekten bağımsız olan denklemlerin sayısı matrisin **rank**'ıdır. 1. bölümde
iki vericinin de aynı uçta bulunduğu yol, birbirine eşit $(1, 1)$ ve $(1, 1)$ satırlarından oluşan ve determinantı 0 olan bir matrise götürmüştü.

## A.5 Dönme matrisleri

Koordinatları $(x, y)$ olan bir nokta alın ve *koordinat eksenlerini* saat yönünün tersine $\theta$ açısı kadar döndürün. Yeni eksenlerde koordinatlar nedir? Yeni x ekseninin doğrultusu $(\cos\theta,\sin\theta)$, yeni y ekseninin doğrultusu $(-\sin\theta,\cos\theta)$ olur. Yeni koordinatlar bu doğrultulardaki bileşenlerdir, yani skaler çarpımlardır:

```math
\begin{pmatrix}x'\\y'\end{pmatrix} = \begin{pmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{pmatrix}\begin{pmatrix}x\\y\end{pmatrix} . \tag{A.11}
```

Bunun yerine eksenler yerinde durur ve *nokta* saat yönünün tersine $\theta$ kadar döndürülürse sinüslerin işaretleri ters olur. İkisinden hangisinin kastedildiğini her zaman sorun.

Uzayda üçüncü eksen etrafındaki dönme $z$'ye dokunmaz; bu yüzden matrise $(0, 0, 1)$ biçiminde üçüncü bir satır ve sütun eklenir. Eksenleri döngüsel olarak değiştirerek (1 yerine 2, 2 yerine 3, 3 yerine 1) [3. bölümdeki](03-coordinates.md) (3.17) denkleminin üç temel matrisi $\mathbf R_1$, $\mathbf R_2$, $\mathbf R_3$ elde edilir.

Bir dönme matrisinin satırları birbirine dik birim vektörlerdir. Demek ki $\mathbf R\mathbf R^\top$ satırların skaler çarpımlarını içerir: köşegende birler, başka her yerde sıfırlar:

```math
\mathbf R\,\mathbf R^\top=\mathbf I \quad\Rightarrow\quad \mathbf R^{-1}=\mathbf R^\top . \tag{A.12}
```

Böyle bir matrise **ortogonal** denir. Uzunlukları değiştirmez, çünkü $\lVert\mathbf R\mathbf x\rVert^2 = \mathbf x^\top\mathbf R^\top\mathbf R\mathbf x = \mathbf x^\top\mathbf x$.

## A.6 Karesel formlar ve pozitif tanımlı matrisler

Simetrik bir $\mathbf M$ matrisi için şu sayıyı ele alalım:

```math
q(\mathbf x) = \mathbf x^\top\mathbf M\,\mathbf x = \sum_{i,j}m_{ij}x_ix_j \tag{A.13}
```

Buna **karesel form** denir. $\mathbf M$'nin satırları $(2, 1)$ ve $(1, 3)$ ise karesel form $2x_1^2+2x_1x_2+3x_2^2$ olur. En küçük karelerdeki residual karelerinin ağırlıklı toplamı da bu türdendir.

Sıfır dışındaki her vektör için $\mathbf x^\top\mathbf M\mathbf x>0$ ise $\mathbf M$ **pozitif tanımlıdır**. Bu, pozitif sayının matris karşılığıdır. Örnekteki matris pozitif tanımlıdır, çünkü $2x_1^2+2x_1x_2+3x_2^2=(x_1+x_2)^2+x_1^2+2x_2^2$. İki bilgi önemlidir:

* $\mathbf A$'nın sütunları bağımsızsa $\mathbf A^\top\mathbf A$ pozitif tanımlıdır; çünkü $\mathbf x^\top\mathbf A^\top\mathbf A\mathbf x=\lVert\mathbf A\mathbf x\rVert^2$ yalnız $\mathbf A\mathbf x=\mathbf 0$ iken sıfırdır.
* Bir kovaryans matrisi pozitif tanımlıdır (ya da en azından hiçbir zaman negatif değildir); çünkü A.15 kısmının gösterdiği gibi $\mathbf b^\top\mathbf Q\mathbf b$, $\mathbf b^\top\mathbf x$'in varyansıdır ve bir varyans negatif olamaz. Hesaplanan bir kovaryans matrisinin köşegeninde negatif bir eleman varsa bir şeyler ters gitmiştir.

## A.7 Üçgen ayrıştırmalar: Cholesky ve LDL

Üçgen bir sistem, yok etmenin sonunda olduğu gibi yerine koymayla hemen çözülür. Bu yüzden bir matrisi üçgen matrislerin çarpımı olarak yazmak yararlıdır. Pozitif tanımlı bir $\mathbf M$ matrisi için, köşegeni pozitif olan ve aşağıdaki eşitliği sağlayan tek bir $\mathbf G$ alt üçgen matrisi vardır:

```math
\mathbf M=\mathbf G\,\mathbf G^\top . \tag{A.14}
```

Buna **Cholesky ayrıştırması** denir ([Koch, 1999][koch-1999]); bir tür kareköktür. $\mathbf G$'yi çarpıp karşılaştırarak buluruz:

```math
\begin{pmatrix}g_{11}&0\\g_{21}&g_{22}\end{pmatrix}\begin{pmatrix}g_{11}&g_{21}\\0&g_{22}\end{pmatrix}
=\begin{pmatrix}g_{11}^2&g_{11}g_{21}\\g_{11}g_{21}&g_{21}^2+g_{22}^2\end{pmatrix}
=\begin{pmatrix}4&2\\2&10\end{pmatrix} .
```

Sol üstten $g_{11}=2$ çıkar; sonra $g_{21}=2/2=1$; sonra $g_{22}=\sqrt{10-1}=3$. Daha büyük matrislerde aynı biçimde sütun sütun devam edilir:

```math
g_{jj}=\sqrt{m_{jj}-\sum_{k<j}g_{jk}^2}, \qquad g_{ij}=\frac{1}{g_{jj}}\left(m_{ij}-\sum_{k<j}g_{ik}g_{jk}\right)\quad(i>j) . \tag{A.15}
```

Kök altındaki bir sayı pozitif değilse matris pozitif tanımlı değildir. Alışılmış test budur.

Bu neye yarar? Birincisi, çözmeye: $\mathbf G\mathbf G^\top\mathbf x=\mathbf y$ iki adımda çözülür, önce ileriye doğru $\mathbf G\mathbf z=\mathbf y$, sonra geriye doğru $\mathbf G^\top\mathbf x=\mathbf z$. İkincisi, simülasyona: $\mathbf z$, varyansı 1 olan bağımsız rastgele sayılardan oluşan bir vektörse $\mathbf G\mathbf z$'nin kovaryans matrisi $\mathbf M$ olur. Üçüncüsü, bunun tersine: korelasyonlu ölçüleri $\mathbf G^{-1}$ ile çarpmak onları bağımsız yapar.

Kareköklerden kaçınılabilir. $\mathbf G$'nin köşegenini dışarı alın: $\mathbf L$'nin köşegeninde birler bulunsun, $\mathbf D$ de köşegen bir matris olsun:

```math
\mathbf M=\mathbf L\,\mathbf D\,\mathbf L^\top, \qquad
\begin{pmatrix}4&2\\2&10\end{pmatrix}=\begin{pmatrix}1&0\\0.5&1\end{pmatrix}\begin{pmatrix}4&0\\0&9\end{pmatrix}\begin{pmatrix}1&0.5\\0&1\end{pmatrix} . \tag{A.16}
```

$\mathbf M$ bir kovaryans matrisiyse $\mathbf D$'deki sayıların bir anlamı vardır: 4 birinci büyüklüğün varyansıdır, 9 ise birincisi bilindiğinde ikincide hâlâ kalan varyanstır. Bunlar **koşullu varyanslardır**. İkinci büyüklüğün varyansı 10'du; birincinin bilinmesi onu 9'a indirdi. Sağ alt köşeden başlayıp $\mathbf M=\mathbf L^\top\mathbf D\mathbf L$ da yazılabilir; o zaman sonuncu büyüklük başa geçer. Bu biçim,
[17. bölümdeki](17-integer-ambiguities.md) tam sayı aramasının kalbidir.

## A.8 Özdeğerler ve özvektörler

Simetrik bir matris uzayı farklı doğrultularda farklı oranlarda uzatır. Yalnız uzatılan, döndürülmeyen doğrultulara **özvektör** ($\mathbf e$), uzatma çarpanlarına **özdeğer** ($\kappa$) denir:

```math
\mathbf M\,\mathbf e=\kappa\,\mathbf e . \tag{A.17}
```

Simetrik bir $n\times n$ matrisin $n$ gerçel özdeğeri ve birbirine dik $n$ özvektörü vardır. Özdeğerleri bulmak için $(\mathbf M-\kappa\mathbf I)\mathbf e=\mathbf 0$ yazın. Sıfırdan farklı bir çözüm ancak parantez içindeki matris tekilse vardır; demek ki determinantı sıfır olmalıdır. Satırları $(2, 1)$ ve $(1, 2)$ olan matris için:

```math
(2-\kappa)^2-1=0 \quad\Rightarrow\quad \kappa=3 \ \text{veya}\ \kappa=1 .
```

$\kappa=3$ için $-e_1+e_2=0$ denklemi $(1, 1)$ doğrultusunu, $\kappa=1$ için $(1, -1)$ doğrultusunu verir. Bir kovaryans matrisinde özvektörler hata elipsinin eksenleri, özdeğerler de bu eksenler boyunca varyanslardır ([3. bölüm](03-coordinates.md)).

Özvektörleri ortogonal $\mathbf E$ matrisinin sütunları yapıp $\mathbf M=\mathbf E\mathrm{diag}(\kappa_1,\dots,\kappa_n)\mathbf E^\top$ yazınca birkaç bilgi çıkar: iz, özdeğerlerin toplamıdır; determinant, çarpımlarıdır; matris ancak ve ancak hepsi pozitifse pozitif tanımlıdır. En büyük özdeğerin en küçüğe oranı olan **koşul sayısı** (condition number), bir denklemin çözümünün ne kadar duyarlı olduğunu söyler. Bu sayı $10^8$ ise sekiz basamağa kadar kayıp olabilir.

```python
import numpy as np

M = np.array([[4.0, 2.0], [2.0, 10.0]])
G = np.linalg.cholesky(M)
D = np.diag(np.diag(G) ** 2)
L = G / np.diag(G)
print("Cholesky factor:", G.tolist())
print("L:", L.tolist(), "  D:", np.diag(D).tolist())
print("L D L^T gives M again:", np.allclose(L @ D @ L.T, M))
values, vectors = np.linalg.eigh(M)
print("eigenvalues:", values.round(4))
print("sum", values.sum().round(6), "= trace", np.trace(M))
print("product", values.prod().round(6), "= determinant", round(np.linalg.det(M), 6))
```

```text
Cholesky factor: [[2.0, 0.0], [1.0, 3.0]]
L: [[1.0, 0.0], [0.5, 1.0]]   D: [4.0, 9.0]
L D L^T gives M again: True
eigenvalues: [ 3.3944 10.6056]
sum 14.0 = trace 14.0
product 36.0 = determinant 36.0
```

## A.9 Türevler

### Tek değişken

$f'(x)=\frac{df}{dx}$ türevi, fonksiyonun $x$'teki eğimidir: çok küçük bir değişimde, $x$'in birimi başına $f$'nin ne kadar değiştiğini gösterir:

```math
f'(x)=\lim_{h\to0}\frac{f(x+h)-f(x)}{h} . \tag{A.18}
```

Şu kurallar kitaptaki hemen hemen her şeye yeter:

| fonksiyon | türev | fonksiyon | türev |
|---|---|---|---|
| $x^n$ | $n x^{n-1}$ | $\sin x$ | $\cos x$ |
| $\sqrt x$ | $\tfrac{1}{2\sqrt x}$ | $\cos x$ | $-\sin x$ |
| $1/x$ | $-1/x^2$ | $\tan x$ | $1/\cos^2x$ |
| $e^x$ | $e^x$ | $\arctan x$ | $1/(1+x^2)$ |
| $\ln x$ | $1/x$ | $a f+b g$ | $a f'+b g'$ |
| $f\cdot g$ (çarpım) | $f'g+fg'$ | $f(g(x))$ (zincir) | $f'(g(x)) g'(x)$ |

Zincir kuralının sözle anlatımı: dış türev çarpı iç türev. $\sqrt{1+x^2}$ için dış fonksiyon kök, iç fonksiyon $1+x^2$ olduğundan türev $\frac{1}{2\sqrt{1+x^2}}\cdot2x$ olur.

### Birden çok değişken

Birden çok değişkenli bir fonksiyonun her doğrultuda bir eğimi vardır. **Kısmi türev** $\partial f/\partial x$, yalnız $x$ değişip öteki bütün değişkenler sabit tutulduğunda bulunan eğimdir. Ötekiler sabit sayıymış gibi hesaplanır. Bütün kısmi türevlerin vektörüne **gradyan** denir:

```math
\nabla f=\begin{pmatrix}\partial f/\partial x\\\partial f/\partial y\end{pmatrix}, \qquad df=\frac{\partial f}{\partial x}dx+\frac{\partial f}{\partial y}dy=\nabla f\cdot d\mathbf x . \tag{A.19}
```

Toplam diferansiyel denen ikinci denklem, küçük bir adımda değişimlerin toplandığını söyler. Bu bir skaler çarpım olduğu için değişim, adım gradyan doğrultusundaysa en büyük, gradyana dikse sıfırdır. Gradyan yokuş yukarıyı gösterir ve **eşit yükseklik çizgilerine diktir**. 3. bölüm bunu elipsoidin normali için kullanır.

Birden çok değişkenin birden çok fonksiyonu $f_1,\dots,f_m$ varsa, gradyanları bir matrisin satırları olarak yazılır. Buna **Jacobi matrisi** denir:

```math
\mathbf J=\frac{\partial\mathbf f}{\partial\mathbf x}, \qquad J_{ij}=\frac{\partial f_i}{\partial x_j}, \qquad d\mathbf f=\mathbf J\,d\mathbf x . \tag{A.20}
```

Bir konumlama probleminin $\mathbf A$ tasarım matrisi bir Jacobi matrisidir.

**Bir uzaklığın türevi.** $\rho=\lVert\mathbf r^s-\mathbf r\rVert$ için zincir kuralı şunu verir ([1. bölümdeki](01-the-idea.md) (1.9) denklemiyle karşılaştırın):

```math
\frac{\partial\rho}{\partial\mathbf r}=-\frac{(\mathbf r^s-\mathbf r)^\top}{\rho}=-\mathbf u^\top . \tag{A.21}
```

**Matris ifadelerinin türevleri.** Sabit bir $\mathbf b$ vektörü ve sabit, simetrik bir $\mathbf M$ matrisi için gradyanlar şöyledir:

```math
\nabla(\mathbf b^\top\mathbf x)=\mathbf b, \qquad \nabla(\mathbf x^\top\mathbf M\,\mathbf x)=2\,\mathbf M\,\mathbf x . \tag{A.22}
```

Bunlar $bx$ ve $mx^2$'nin türevlerine benzer. İkincisini kanıtlamak için $\sum_{i,j}m_{ij}x_ix_j$ toplamının $x_k$'ye göre türevini alın. Çarpım kuralı $\sum_jm_{kj}x_j+\sum_im_{ik}x_i$ verir; simetri nedeniyle iki toplam da $\mathbf M\mathbf x$'in $k$ bileşenidir.

### Bilgisayarla türev

Formül karmaşıksa eğim, birbirine komşu iki noktadan hesaplanabilir. Simetrik biçimi olan **merkezi fark** (central difference), sonlu bir $h$ ile kullanılan (A.18)'den çok daha iyidir:

```math
f'(x)\approx\frac{f(x+h)-f(x-h)}{2h}, \qquad \text{hata}\approx\frac{h^2}{6}f'''(x) . \tag{A.23}
```

Hatanın nereden geldiğini bir sonraki kısım gösteriyor. Elle hesapladığınız bir türevi kontrol etmenin en iyi yolu da budur.

## A.10 Taylor serisi: bir eğrinin yerine basit bir şey koymak

Düzgün bir fonksiyona, bir $x_0$ noktasının yakınında, orada değeri ve türevleri aynı olan bir polinomla yaklaşılabilir. $f(x_0+h)=c_0+c_1h+c_2h^2+c_3h^3+\dots$ açılımının katsayılarını arıyoruz. $h=0$ koyunca $c_0=f(x_0)$ çıkar. Bir kez türev alıp $h=0$ koyuyoruz: $c_1=f'(x_0)$. İki kez: $2c_2=f''(x_0)$. Üç kez: $6c_3=f'''(x_0)$. Sonuç:

```math
f(x_0+h)=f(x_0)+f'(x_0)\,h+\tfrac12f''(x_0)\,h^2+\tfrac16f'''(x_0)\,h^3+\dots \tag{A.24}
```

Bu, **Taylor serisidir**. Küçük $x$ için kullandığımız yaklaşık formüllerin hepsi buradan gelir:

```math
\frac{1}{1+x}\approx1-x, \qquad \sqrt{1+x}\approx1+\frac x2, \qquad (1+x)^n\approx1+nx . \tag{A.25}
```

**Doğrusallaştırma**, ikinci terimden sonra durmak demektir. Hata yaklaşık $\frac12f''h^2$ kadardır: adım yarıya inince hata dörtte bire iner. Birden çok değişkende aynısı Jacobi matrisiyle geçerlidir:

```math
\mathbf f(\mathbf x_0+\Delta\mathbf x)\approx\mathbf f(\mathbf x_0)+\mathbf J\,\Delta\mathbf x . \tag{A.26}
```

*Bir uzaklıkta hata ne kadar büyüktür?* Alıcı, uydunun doğrultusuna dik yönde $d$ kadar kaydırılırsa uzaklık $\rho$'dan $\sqrt{\rho^2+d^2}\approx\rho+\frac{d^2}{2\rho}$ değerine çıkar. Doğrusal formül ise değişmediğini söyler. $\rho=20\thinspace 000$ km ve $d=100$ m için hata 0.25 mm, $d=10$ km için 2.5 m olur. Demek ki yaklaşık konum 100 m kadar iyi olmalıdır, yoksa hesap yinelenir.

*Merkezi fark.* (A.24)'ü $+h$ ve $-h$ için yazıp birbirinden çıkarın. Çift dereceli terimler yok olur ve $f(x_0+h)-f(x_0-h)=2f'h+\frac{2}{6}f'''h^3+\dots$ kalır. $2h$'ye bölünce (A.23) elde edilir.

## A.11 Newton yöntemi

Doğrudan çözülemeyen bir fonksiyon için $f(x)=0$ olan $x$ sayısını arıyoruz. Bir $x_0$ tahminiyle başlayın, fonksiyonun yerine teğetini koyun ve teğetin sıfırı nerede kestiğini bulun: $f(x_0)+f'(x_0)\Delta x=0$. Bu bir sonraki tahmini verir ve böyle devam eder:

```math
x_{k+1}=x_k-\frac{f(x_k)}{f'(x_k)} . \tag{A.27}
```

![x kare eksi 2 fonksiyonu ve iki Newton adımının teğetleri](figures/chA-newton.svg)

*2'nin karekökü, yani $x^2-2$'nin sıfırı için Newton yöntemi. 3 tahminindeki teğet 1.83'e, oradaki teğet 1.46'ya götürür.*

**Örnek.** $\sqrt2$, $f(x)=x^2-2$ fonksiyonunun sıfırıdır. $f'=2x$ ile kural $x_{k+1}=\frac12\left(x_k+\frac{2}{x_k}\right)$ olur. $x_0=1.5$ ile başlayınca: 1.416 667, 1.414 215 7, 1.414 213 562 4. Doğru basamakların sayısı her adımda iki katına çıkar.

**Neden iki katına çıkar?** $z$ sıfır noktası, $\delta_k=x_k-z$ hata olsun. $x_k$'deki Taylor serisi $0=f(z)=f(x_k)-f'(x_k)\delta_k+\frac12f''\delta_k^2$ verir. $f'(x_k)$'ye bölün ve (A.27)'yi kullanın:

```math
\delta_{k+1}=\delta_k-\frac{f(x_k)}{f'(x_k)}=\frac{f''}{2f'}\,\delta_k^2 . \tag{A.28}
```

Yeni hata eski hatanın karesiyle orantılıdır: $10^{-3}$'ten $10^{-6}$'ya, oradan $10^{-12}$'ye iner. Koşul, yeterince iyi bir başlangıçtır.

Birden çok denklemde, $\mathbf f(\mathbf x)=\mathbf y$ için, bölmenin yerini doğrusal bir sistemin çözümü alır: $\mathbf J\Delta\mathbf x=\mathbf y-\mathbf f(\mathbf x_k)$. 1.5 kısmındaki yöntem budur. Bilinmeyenlerden çok denklem varsa doğrusal sistem en küçük karelerle çözülür; bu biçimine **Gauss-Newton yöntemi** denir ([4. bölüm](04-least-squares.md)).

## A.12 En küçük değer, koşulsuz ve koşullu

Bir vadinin tabanında zemin düzdür. Demek ki bir fonksiyonun minimumunda bütün kısmi türevler sıfırdır, $\nabla f=\mathbf 0$. $\mathbf M$ pozitif tanımlıysa $f=\frac12\mathbf x^\top\mathbf M\mathbf x-\mathbf b^\top\mathbf x$ için (A.22) denklemi doğrusal bir sistem olan $\mathbf M\mathbf x=\mathbf b$'yi verir. En küçük karelerin doğrusal denklemlere götürmesi bundandır.

Bazen minimumun $g(\mathbf x)=0$ gibi bir koşulu sağlaması gerekir, örneğin "ağırlıkların toplamı birdir". O zaman yalnız $g=0$ çizgisi boyunca hareket edebiliriz. Çözümde $f$'nin bu çizgi boyunca eğimi sıfırdır, dolayısıyla $f$'nin gradyanı çizgiye diktir. $g$'nin gradyanı da çizgiye diktir. Demek ki iki gradyan paraleldir:

```math
\nabla f=k\,\nabla g . \tag{A.29}
```

Bilinmeyen $k$ çarpanına **Lagrange çarpanı** denir. Denklem, "$f-kg$ fonksiyonunun gradyanı sıfırdır" demekle aynı şeyi söyler. Birden çok koşul varsa birden çok çarpan olur.

**Örnek.** Toplamı 10 olan hangi iki sayının kareleri toplamı en küçüktür? $f=x^2+y^2$, $g=x+y-10$. $\nabla f=k\nabla g$ koşulu $2x=k$, $2y=k$ demektir; buradan $x=y$ çıkar ve toplam koşulu $x=y=5$ verir.

## A.13 İntegraller

İntegral, pek çok sayıda çok küçük parçanın toplamıdır. $v(t)$ bir hızsa $v dt$, kısa $dt$ süresinde alınan yoldur. Yolun tamamı da şu integraldir:

```math
\int_{t_0}^{t_1}v(t)\,dt \tag{A.30}
```

Bu, $v$ eğrisinin altındaki alandır. İntegral almak, türev almanın tersidir: $F'=f$ ise $\int_a^bf dx=F(b)-F(a)$ olur. Demek ki türev tablosu, tersinden okununca bir integral tablosudur. $\int x^ndx=\frac{x^{n+1}}{n+1}$, $\int\frac{dx}{x^2}=-\frac1x$, $\int e^{ax}dx=\frac1ae^{ax}$, $\int\cos(at)dt=\frac1a\sin(at)$.

Böyle bir fonksiyon bilinmiyorsa toplanır. **Yamuk kuralı**, eğrinin yerine $x_0,x_1,\dots$ noktaları arasında doğru parçaları koyar: $\int f dx\approx\sum\frac{f_i+f_{i+1}}{2}(x_{i+1}-x_i)$.

## A.14 Rastgele sayılar

### Ortalama ve varyans

Bir uzaklığı yüz kez ölçün, birbirinden biraz farklı yüz sayı elde edersiniz. Bir sonrakini önceden söyleyemeyiz, ama olası bütün sayıların kümesi hakkında bir şey söyleyebiliriz. Bir **rastgele değişken** $x$, bir $p(x)$ olasılık yoğunluğuyla tanımlanır ([Koch, 1999][koch-1999]): $a$ ile $b$ arasında bir değerin olasılığı $\int_a^bp(x)dx$ kadardır.

**Beklenen değer** $\mathrm{E}(x)$, olası bütün değerler üzerinden ortalamadır. **Varyans**, ondan sapmaların karelerinin ortalamasıdır; varyansın karekökü de **standart sapmadır** ($\sigma$):

```math
\mu=\mathrm{E}(x), \qquad \sigma^2=\mathrm{E}\left((x-\mu)^2\right)=\mathrm{E}(x^2)-\mu^2 . \tag{A.31}
```

(Son biçim, çarpımı açınca çıkar: $\mathrm{E}(x^2)-2\mu\mathrm{E}(x)+\mu^2$.) Standart sapmanın birimi ölçünün birimidir ve tipik bir sapmanın aşağı yukarı ne büyüklükte olduğunu söyler.

$n$ ölçüden bu sayıları yalnız kestirebiliriz:

```math
\bar x=\frac1n\sum_{i=1}^nx_i, \qquad s^2=\frac{1}{n-1}\sum_{i=1}^n(x_i-\bar x)^2 . \tag{A.32}
```

Neden $n-1$? Sapmalar aynı verinin ortalamasından alınır; ortalama kendini verilere uydurduğu için sapmalar biraz küçük çıkar. Tek ölçüde sapma sıfırdır ve hiçbir şey söylemez, $0/0$. Genel olarak bölen, ölçü sayısından bu ölçülerle kestirilen büyüklüklerin sayısının çıkarılmasıyla bulunur.

### Normal dağılım

Çok sayıda küçük ve bağımsız hatanın toplamı, tek tek hatalar nasıl olursa olsun, hemen hemen her zaman aynı çan eğrisini izler (merkezi limit teoremi, burada türetilmiyor). Bu eğri **normal dağılımdır**:

```math
p(x)=\frac{1}{\sigma\sqrt{2\pi}}\exp\left(-\frac{(x-\mu)^2}{2\sigma^2}\right) . \tag{A.33}
```

![Normal dağılım; bir, iki ve üç standart sapma içinde kalan değerlerin payları](figures/chA-normal.svg)

*Normal dağılım. Değerlerin %68.3'ü ortalamadan bir standart sapma uzaklık içinde kalır, %95.4'ü iki, %99.73'ü üç standart sapma içinde.*

$\mu=0$, $\sigma=1$ için $x$'ten küçük bir değerin olasılığı $\Phi(x)$ ile gösterilir. Basit bir formülü yoktur, ama onunla yakından ilgili olan **hata fonksiyonu** erf her bilgisayarda bulunur:

```math
P(\lvert x\rvert<k\sigma)=2\Phi(k)-1=\mathrm{erf}\left(\frac{k}{\sqrt2}\right) . \tag{A.34}
```

| $k$ | 1 | 1.96 | 2 | 2.58 | 3 | 4 |
|---|---:|---:|---:|---:|---:|---:|
| $\pm k\sigma$ içinde | %68.3 | %95.0 | %95.4 | %99.0 | %99.73 | %99.994 |

Demek ki 300 iyi ölçüden yaklaşık biri $3\sigma$'dan fazla sapar. Gerçek ölçülerde outlier (kaba hatalı ölçü) bundan çoktur. Multipath hataları ise hiç normal dağılımlı değildir.

### Kovaryans ve korelasyon

İki rastgele büyüklük birlikte değişebilir. Bir alıcının kestirilen yüksekliği ile kestirilen saat hatası buna örnektir: biri fazla büyükse genellikle öteki de öyledir. **Kovaryans** bunu ölçer:

```math
\sigma_{xy}=\mathrm{E}\left((x-\mu_x)(y-\mu_y)\right), \qquad r_{xy}=\frac{\sigma_{xy}}{\sigma_x\sigma_y} . \tag{A.35}
```

İkisi çoğunlukla aynı yönde sapıyorsa çarpımlar pozitiftir. **Korelasyon katsayısı** $r$ birimsizdir ve $-1$ ile $1$ arasındadır. Bağımsız büyüklüklerin kovaryansı sıfırdır.

![Korelasyonu 0, 0.8 ve eksi 0.95 olan üç nokta bulutu](figures/chA-correlation.svg)

*Simülasyon: standart sapması 1 olan rastgele sayı çiftleri, üç farklı korelasyonla.*

Rastgele değişkenlerden oluşan bir $\mathbf x$ vektörü için bütün varyanslar ve kovaryanslar **kovaryans matrisini** oluşturur:

```math
\mathbf Q_x=\mathrm{E}\left((\mathbf x-\boldsymbol\mu)(\mathbf x-\boldsymbol\mu)^\top\right) . \tag{A.36}
```

Köşegeninde varyanslar bulunur. Simetriktir, çünkü $\sigma_{xy}=\sigma_{yx}$.

## A.15 Kovaryansların yayılması

Kitapta en çok kullanılan formül budur ([Ghilani, 2017][ghilani-2017], 6. bölüm). $\mathbf z=\mathbf B\mathbf x+\mathbf b$, kovaryans matrisi $\mathbf Q_x$ olan rastgele $\mathbf x$ büyüklüklerinden hesaplansın. Beklenen değer bir toplamdır, dolayısıyla sabit çarpanlar dışarı alınabilir: $\mathrm{E}(\mathbf z)=\mathbf B\boldsymbol\mu+\mathbf b$. Sapma $\mathbf z-\mathrm{E}(\mathbf z)=\mathbf B(\mathbf x-\boldsymbol\mu)$ olur ve buradan şu çıkar:

```math
\mathbf Q_z=\mathrm{E}\left(\mathbf B(\mathbf x-\boldsymbol\mu)(\mathbf x-\boldsymbol\mu)^\top\mathbf B^\top\right)=\mathbf B\,\mathbf Q_x\,\mathbf B^\top . \tag{A.37}
```

Türetmede normal dağılım gerekmedi; eklenen $\mathbf b$ sabitinin de etkisi yok. Doğrusal olmayan bir $\mathbf z=\mathbf f(\mathbf x)$ fonksiyonunu doğrusallaştırırız; o zaman $\mathbf B$, ortalamadaki Jacobi matrisidir. Fonksiyon, hataların yayıldığı aralıkta doğruya yakın olduğu sürece bu iyi bir yaklaşımdır.

Üç özel durum:

*İki büyüklüğün toplamı ve farkı.* $z=x\pm y$ için $\mathbf B=(1, \pm1)$ ve sonuç şudur:

```math
\sigma_z^2=\sigma_x^2+\sigma_y^2\pm2\sigma_{xy} . \tag{A.38}
```

Bağımsız hataların kareleri toplanır; bu, toplam için olduğu kadar fark için de geçerlidir: 3 mm ile 4 mm, 5 mm eder. Pozitif bir kovaryans farkı daha doğru yapar. Alıcılar arasındaki farkların bu kadar iyi olması bundandır: ortak hatalar yüksek korelasyonludur.

Aynı $\sigma$ ile yapılmış *$n$ bağımsız ölçünün ortalaması.* $\mathbf B$, değeri $1/n$ olan $n$ elemandan oluşur; dolayısıyla varyans $n\cdot\sigma^2/n^2$ olur:

```math
\sigma_{\bar x}=\frac{\sigma}{\sqrt n} . \tag{A.39}
```

Dört kat ölçü, hatayı yarıya indirir. **Bu yalnız bağımsız hatalar için geçerlidir.** Her saniye yapılan, ama hataları ancak dakikada bir değişen ölçülerin değeri, sayılarının söylediğinden 60 kat azdır. Bütün çiftlerin korelasyonu $r$ ise ortalamanın varyansı $\frac{\sigma^2}{n}(1+(n-1)r)$ olur; bu da sıfıra değil, $r\sigma^2$'ye yaklaşır.

*İki frekansın doğrusal kombinasyonu.* Aynı büyüklükte ve bağımsız gürültüyle $z=a x+b y$ için $\sigma_z=\sqrt{a^2+b^2}\sigma$ olur. GPS L1 ve L2'nin ionosphere-free kombinasyonunda, $a=2.546$ ve $b=-1.546$ ile, gürültü 2.98 kat büyür.

```python
rng = np.random.default_rng(7)
Q = np.array([[9.0, 4.8], [4.8, 4.0]])                               # correlation 0.8
B = np.array([[1.0, -1.0], [0.5, 0.5]])                              # difference and mean
x = np.linalg.cholesky(Q) @ rng.standard_normal((2, 500_000))        # simulated pairs
print("formula   ", (B @ Q @ B.T).round(3).tolist())
print("simulation", np.cov(B @ x).round(2).tolist())
```

```text
formula    [[3.4, 2.5], [2.5, 5.65]]
simulation [[3.39, 2.49], [2.49, 5.64]]
```

## A.16 Kareler için üç dağılım

Residual'lar, karelerinin toplamına bakılarak değerlendirilir. Aşağıdaki dağılımlar hangi toplamların beklendiğini söyler ([Koch, 1999][koch-1999]).

**Ki-kare (chi-square).** $z_1,\dots,z_n$ bağımsız, ortalaması 0 ve varyansı 1 olan normal dağılımlı değişkenler olsun. Karelerinin toplamı, **serbestlik derecesi** $n$ olan ki-kare dağılımına uyar:

```math
\chi^2_n=\sum_{i=1}^nz_i^2, \qquad \mathrm{E}(\chi^2_n)=n, \qquad \mathrm{var}(\chi^2_n)=2n . \tag{A.40}
```

Ortalama $n$ olur, çünkü her biri için $\mathrm{E}(z^2)=\sigma^2=1$. (Varyans için, türetmediğimiz bir integral olan $\mathrm{E}(z^4)=3$ kullanılır.) Demek ki 100 karenin toplamı normalde yaklaşık 72 ile 128 arasındadır, yani $100\pm2\sqrt{200}$. Toplam 400 ise hatalar varsayılanın iki katıdır.

Daha genel olarak, $\mathbf x$, ortalaması $\boldsymbol\mu$ ve kovaryans matrisi $\mathbf Q$ olan $n$ elemanlı normal dağılımlı bir vektörse şu geçerlidir:

```math
(\mathbf x-\boldsymbol\mu)^\top\mathbf Q^{-1}(\mathbf x-\boldsymbol\mu)\ \text{dağılımı:}\ \chi^2_n . \tag{A.41}
```

Bunu görmek için $\mathbf Q=\mathbf G\mathbf G^\top$ Cholesky çarpanını alın ve $\mathbf z=\mathbf G^{-1}(\mathbf x-\boldsymbol\mu)$ koyun. (A.37)'ye göre $\mathbf z$'nin kovaryans matrisi $\mathbf G^{-1}\mathbf G\mathbf G^\top\mathbf G^{-\top}=\mathbf I$ olur; demek ki elemanları bağımsızdır, varyansları 1'dir ve karesel form $\mathbf z^\top\mathbf z$'dir. İki konumun farklı olup olmadığını sormanın doğru yolu budur: bileşen bileşen değil, kovaryans matrisinin tamamıyla.

İki serbestlik derecesi için dağılımın biçimi basittir: $P(\chi_2^2<x)=1-e^{-x/2}$; bu 3.7 kısmında türetildi. Ötekiler için tablolar veya programlar kullanılır. Aşağıdaki sınırlar verilen olasılıkla aşılır:

| serbestlik derecesi | 1 | 2 | 3 | 4 | 10 | 100 |
|---|---:|---:|---:|---:|---:|---:|
| %5 | 3.84 | 5.99 | 7.81 | 9.49 | 18.3 | 124.3 |
| %1 | 6.63 | 9.21 | 11.34 | 13.28 | 23.2 | 135.8 |
| %0.1 | 10.83 | 13.82 | 16.27 | 18.47 | 29.6 | 149.4 |

Tablo gerektirmeyen iyi bir yaklaşım [Wilson ve Hilferty (1931)][wilson-hilferty-1931] tarafından verilmiştir: $\chi_n^2/n$'nin küp kökü hemen hemen normal dağılımlıdır. $k$, normal dağılımın aynı olasılıktaki sınırıysa (%5 için 1.645) şu geçerlidir:

```math
\chi^2_n\approx n\left(1-\frac{2}{9n}+k\sqrt{\frac{2}{9n}}\right)^3 . \tag{A.42}
```

**Student t dağılımı.** "Bu residual üç standart sapmadan büyük mü?" testi $\sigma$'nın bilindiğini varsayar. $\sigma$ aynı az sayıdaki veriden kestirilmişse kestirilen $s$'nin kendisi de belirsizdir ve büyük oranlar daha sık görülür. Standart normal bir değişkenin, standart sapmasının bağımsız bir kestirimine oranı şudur:

```math
t_n=\frac{z}{\sqrt{\chi^2_n/n}} , \tag{A.43}
```

Bu oran, serbestlik derecesi $n$ olan Student dağılımına uyar. Büyük $n$ için normal dağılıma dönüşür. Küçük $n$ için kuyrukları daha kalındır: serbestlik derecesi 5 iken %95 sınırları $\pm1.96$ değil, $\pm2.57$ olur.

**Fisher F dağılımı** iki varyansı karşılaştırır. Bağımsız iki kestirimin oranı şudur:

```math
F_{m,n}=\frac{\chi^2_m/m}{\chi^2_n/n} , \tag{A.44}
```

İkisi de aynı varyansı kestiriyorsa bu oran 1'e yakındır. 1'in çok üzerinde bir F değeri, birinci varyansın gerçekten daha büyük olduğunu söyler. $t$'nin karesi, payının serbestlik derecesi bir olan bir $F$'dir, çünkü $z^2$ bir $\chi^2_1$ değişkenidir.

```python
from math import erf, sqrt

print("inside 1, 2, 3 sigma:", [round(100 * erf(k / sqrt(2)), 2) for k in (1, 2, 3)], "%")
wilson = lambda k, n: n * (1 - 2 / (9 * n) + k * sqrt(2 / (9 * n))) ** 3
print("5 % limits, equation (A.42):", [round(wilson(1.6449, n), 2) for n in (1, 2, 3, 4, 10, 100)])

z = rng.standard_normal((400_000, 6))                            # check of the tables by simulation
chi3 = (z[:, :3] ** 2).sum(axis=1)
print(f"chi-square with 3 degrees of freedom above 7.81: {100 * np.mean(chi3 > 7.81):.1f} %")
t5 = z[:, 0] / np.sqrt((z[:, 1:] ** 2).sum(axis=1) / 5)
for limit in (2.57, 1.96):
    print(f"t with 5 degrees of freedom outside {limit}: {100 * np.mean(np.abs(t5) > limit):.1f} %")
```

```text
inside 1, 2, 3 sigma: [68.27, 95.45, 99.73] %
5 % limits, equation (A.42): [3.75, 5.94, 7.78, 9.46, 18.29, 124.34]
chi-square with 3 degrees of freedom above 7.81: 5.0 %
t with 5 degrees of freedom outside 2.57: 5.0 %
t with 5 degrees of freedom outside 1.96: 10.7 %
```

## A.17 RMS ve standart sapma

$n$ tane $\varepsilon_i$ hatasının **karesel ortalaması** (root mean square, RMS) şudur:

```math
\text{RMS}=\sqrt{\frac1n\sum_{i=1}^n\varepsilon_i^2} . \tag{A.45}
```

Standart sapmaya benzer, ama hatalar kendi ortalamalarından değil, *gerçek değerden* (veya bir referanstan) sayılır. Ortalama hata $m$, bu ortalamaya göre standart sapma $s$ ise ($n$ böleniyle), (A.31) denklemi şunu verir:

```math
\text{RMS}^2=m^2+s^2 . \tag{A.46}
```

RMS sabit bir kaymayı içerir, standart sapma içermez. Bir alıcı, 10 mm yanlış olan bir noktanın çevresinde 2 mm saçılıyorsa standart sapma 2 mm, RMS 10.2 mm'dir. Yalnız standart sapmayı veren kişi kaymayı gizlemiş olur. Bir doğruluk değeri okuduğunuzda her zaman sorun: neye göre ve ikisinden hangisi?

Yatay hata iki bileşeni birleştirir: $\text{RMS}_H=\sqrt{\text{RMS}_E^2+\text{RMS}_N^2}$. Aynı kalitede, tek bir bileşenin değerinden $\sqrt2$ kat büyüktür.

Bir hata kümesini, birkaç outlier'dan etkilenmeden anlatan birkaç sayı daha vardır. **Medyan**, sıralanmış listenin ortasındaki değerdir. **95. yüzdelik**, hataların %95'inin aşmadığı değerdir. **Medyan mutlak sapma** (median absolute deviation), 1.4826 ile çarpılınca, verinin üçte biri anlamsız olsa bile kullanılabilir kalan bir $\sigma$ kestirimidir. (Çarpan $1/0.6745$'tir; normal dağılımda değerlerin yarısı $\pm0.6745\sigma$ içindedir.)

## A.18 Bilgisayarda sayılar

Bilgisayar bir gerçel sayıyı sonlu sayıda basamakla saklar; alışılmış türde (64 bit) bu yaklaşık 16 ondalık basamaktır. Bunun iki sonucu önemlidir.

**Büyük artı küçük.** 16 777 216 ile 33 554 432 arasında (metre cinsinden bir pseudorange'in büyüklüğü) komşu sayılar birbirinden $3.7\times10^{-9}$ uzaktadır. Bu her şeye yeter. Ama bir saatin yıllar boyunca biriken faz sayımı veya gün sayısı olarak yazılmış bir tarih, önemli basamaklarını yitirebilir ([2. bölüm](02-time.md)).

**Basamak kaybı (cancellation).** Birbirine çok yakın iki sayı çıkarılırsa baştaki basamaklar birbirini götürür ve son basamaklardaki hatalar başa geçer. Örnek: $x=10^{15}$ için $\sqrt{x+1}-\sqrt x$. İki kök de yaklaşık 31 622 776.6'dır; yalnız son basamakları farklıdır. Çaresi, formülü birbirine yakın sayılar çıkarılmayacak biçimde yeniden yazmaktır; burada $\frac{\sqrt{x+1}+\sqrt x}{\sqrt{x+1}+\sqrt x}$ ile çarpıyoruz:

```math
\sqrt{x+1}-\sqrt x=\frac{1}{\sqrt{x+1}+\sqrt x} . \tag{A.47}
```

```python
x = 1e15
print("subtraction:", np.sqrt(x + 1) - np.sqrt(x))
print("rewritten:  ", 1 / (np.sqrt(x + 1) + np.sqrt(x)))
print("0.1 + 0.2 == 0.3:", 0.1 + 0.2 == 0.3)
for h in (1e-1, 1e-3, 1e-5, 1e-8, 1e-12):                        # central difference of 1/x at x = 3
    slope = (1 / (3 + h) - 1 / (3 - h)) / (2 * h)
    print(f"h = {h:.0e}: error of the derivative {abs(slope + 1 / 9):.0e}")
```

```text
subtraction: 1.862645149230957e-08
rewritten:   1.5811388300841893e-08
0.1 + 0.2 == 0.3: False
h = 1e-01: error of the derivative 1e-04
h = 1e-03: error of the derivative 1e-08
h = 1e-05: error of the derivative 4e-12
h = 1e-08: error of the derivative 9e-10
h = 1e-12: error of the derivative 6e-06
```

Çıkarma işleminin sonucu %18 yanlıştır. Son satırlar iki düşmanı iş başında gösteriyor: $h$ büyükse (A.23) yaklaşımı kötüdür, $h$ çok küçükse basamak kaybı onu bozar. En iyi değer ikisinin arasındadır. Onlardan önceki satır, kayan noktalı sayıları hiçbir zaman eşitlikle sınamamanız için bir uyarıdır; farklarının küçük olup olmadığına bakın.

Jeodezide alışılmış çare, *yaklaşık değerlerden farklarla* hesap yapmaktır. O zaman bilinmeyenler binlerce kilometre değil santimetredir ve yuvarlama zarar vermez.

## A.19 Kendinizi sınayın

1. $(2, 3, 6)$ vektörünün uzunluğunu, $(1, 0, 1)$ ile skaler çarpımını ve iki vektör arasındaki açıyı hesaplayın.
2. Satırları $(1, 2)$ ve $(3, 4)$ olan matrisi, (A.10)'dan bulduğunuz tersiyle çarpın.
3. Bir vektör bir dönme matrisiyle döndürülüyor. Şunlardan hangileri değişir: uzunluğu, bileşenleri, aynı biçimde döndürülen başka bir vektörle skaler çarpımı?
4. $\sqrt{x^2+y^2}$ fonksiyonunun $\partial/\partial y$ türevi $(3, 4)$ noktasında nedir?
5. 10'un küp kökünü, 2 tahmininden başlayarak iki Newton adımıyla bulun.
6. $x$ ve $y$'nin standart sapmaları 5 mm ve 12 mm. Bağımsızlarsa $x-y$'nin standart sapması ne kadardır? Korelasyon 1 ise?
7. $\sigma=30$ cm olan kaç bağımsız ölçü, ortalamanın $\sigma=1$ cm olması için gerekir? Saniyede bir ölçü yapan bir alıcı buna neden 15 dakika sonra ulaşamaz?
8. Bir yükseklik iki kez, her seferinde $\sigma=3$ mm ile belirleniyor: 100.012 m ve 100.004 m. Fark anlamlı mıdır?
9. Bir hata kümesinin ortalaması 4 mm, standart sapması 3 mm. RMS ne kadardır?
10. Serbestlik derecesi 50 olan normalize edilmiş residual karelerinin toplamı 130. Ne sonuca varırsınız?

**Yanıtlar.**

1. Uzunluk $\sqrt{4+9+36}=7$. Skaler çarpım $2+6=8$. $\cos\gamma=8/(7\sqrt2)=0.808$, $\gamma=36.1^\circ$.
2. Determinant $4-6=-2$, ters matrisin satırları $(-2, 1)$ ve $(1.5, -0.5)$, çarpım birim matristir.
3. Yalnız bileşenler değişir.
4. $y/\sqrt{x^2+y^2}=4/5=0.8$.
5. $f=x^3-10$, $f'=3x^2$. $x_1=2+2/12=2.1667$, $x_2=2.1667-0.1713/14.0833=2.1545$. Gerçek değer 2.154 43'tür.
6. 13 mm; korelasyon için (A.38) ile $\sqrt{25+144-120}=7$ mm.
7. $30^2=900$. Bu, saniyede bir ölçüyle 15 dakika eder; ama kodun hataları, çoğunlukla multipath, dakikalarca benzer kalır, dolayısıyla ölçüler bağımsız değildir.
8. 8 mm'lik farkın standart sapması $3\sqrt2=4.2$ mm'dir. $8/4.2=1.9$, 1.96'nın hemen altındadır. %95 düzeyinde anlamlı değildir.
9. $\sqrt{16+9}=5$ mm, denklem (A.46).
10. Beklenen $50\pm10$ değeridir ($\sqrt{2\cdot50}=10$). 130, bunun sekiz standart sapma üzerindedir. Ya hatalar varsayılandan yaklaşık $\sqrt{130/50}=1.6$ kat büyüktür, ya outlier'lar vardır ya da model eksiktir.

## Okuma önerileri

* [Koch (1999)][koch-1999]: doğrusal modellerin istatistiği, bütün kanıtlarla.
* [Ghilani (2017)][ghilani-2017]: aynısı, ölçmeciler için ve çözülmüş çok sayıda örnekle.
* [Wilson ve Hilferty (1931)][wilson-hilferty-1931]: ki-kare dağılımı için yaklaşım.

[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[koch-1999]: appendix-e-bibliography.md#koch-1999
[wilson-hilferty-1931]: appendix-e-bibliography.md#wilson-hilferty-1931
