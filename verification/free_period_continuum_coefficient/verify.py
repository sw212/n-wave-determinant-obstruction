"""S39. Exact rational certificate; Fourier/mesh samples are NOT proof.
Standard Python 3; no numerical dependencies. The compressed signed integers are
a guess for a vector, whose properties are verified rather than trusted."""
from fractions import Fraction as R
from math import comb,isqrt
from bisect import bisect_right
from base64 import b85decode
import struct,zlib
cs=[[613831943410,291505794924,-57895036867,-3025743880,678326690,12871752,-2993052,-5914],[566401327138,1282451819239,-497376976451,-233424591271,63791031298,14438207815,-3751399485,-50862499],[1278453525146,15397412290,-53473212891,-61671635,452864536,1781254,-1752024,6168],[1240768952844,89924132951,-50949378903,-1732774236,435705662,8602409,-1709659,-5923],[1192478555782,108085177699,-727861590110,-89313429669,77930877301,9138319451,-4107449056,50865740],[845105157064,-169398155343,-62818611016,243788502,697580744,5212993,-3035731,6198]]
witness="c-k$RcT|;E(?`!(uy<4p_Sk!G7;GfgC<+=QQKH5YqY^+wK>>TOv13c@9ThtYiWR%qf(`7w*Lz{k>(2N6!CF~~k$a!#oSFIUJ)u2{nQ5tRX4(KZ6Z)#C={%ySam!THoS9z440S7Fbai1fs!n0^B*E2qdApjKsfEnRz(VFt=0YaN!h)t?)q*BxLILxxYXNiSd498Ce16lpM1GU8JD-W}oX=Ewk=JaRlGl{1nAeOumdD)qEsrUmHIM1DHn*AECb!x3ESEVmE0?)iFPBM9$!U&_$!RuK&S@rG%3*v)<uFAm<}l|jWjEoG*-eS+*-h+?Y^M3NZ03kZHq+#Vi&?kA#pLpFG5xZ+m|byMjWZ~#X;dYv`QvUDvmiQ)+0!+PxsX4LxpOA7c{nArx!*doNpZ<+P9D!>woJ-ornb#w{BvhA)h>v6J5S8E9%A~H5###Am;>95@e4QR-S@_fFJMgG+t$w6WNn@>Ysa>=_DwNsyFXLA@1R=OIcf*=Q@g8)T4#Q>O&@32;RzXb!{Q8kEjYt!#|&GlYKCo+J;Qc-m~ML>OSk>kq}zcL(`~<j>DI4(y6sRi-8OVhx9$$7b)-6N@=2#%yWMGnqn)<NM5lEII_;ibPCK}R)4F>&?XfCOJJ8)}UGg~Xa_g`)-#P4oM-JQkmcu3_J8a|A4!b$gVT&Df*vLH&o4Uhcn{0E~8Jit8WuwEE`TEoQ>reD1hdsB&VI46JTWXiXdhU1FZV3+C|AfQ-dEQ}zt~>0|yAIpug~N9I;;?mHoVI|g(>^Tgw7cp!ZFnoEZQRvqUkz~DW#LZSYPQp+u5sFsIH#4%PCMbb)7q@*Hn4QM{nsPiHtwEoXNIKP8-JzSk~`DwPs!<a;`?;FsYr%B-Z;Zv?U`Y3j{W-F)@Rt0=QHe<PZ@S{X|+GKQ|lh0HhHDm$g^roIn@qoqN2ys<zpA8bh-US3jY3C8om1{iK9M9Y}WUZYvx-yRrrm(T>47FzI`b}H$0c58qZ|b&L?uP;bZYV@KCyXK9Gcjd$OSAUAdN+D&xHFNc7QLQp)S5<WEeIp)LNE#_`uAsOeQHw(qjkte-5gF&AZh)eDk)?Kw#;bymtRJ}oy2BuVC}CuOOeko6;uNrhL5;@0noj7~|AuASm#RpLSE*Dy|&Zrm?zO6-$AX6=zIvRhn(VkP?S4q4J=yA(LGO-${r^81R-(k{;?SrfKF!XK@Z(>`luLHugDS!I>1nE$ujvMXfK@5|-lrKK{-BU<*aS}a3yEt2Iy3#8+}^CY6#Us7Yu9O;#Fw&V+#DJ_$y%f|-Or23L6@-TgpeCt0^?j?+u3T4O1tFdFm<6flXZ51K?{uw2$BwW_{kCeX-hDuiV;bKM%lW~`WWM-{EDLXwtnm-yMPg)EX_oaj6`iFs1rqclVu&$qUGrviz?tSFowqNC_i@)^f*;68R`bn)EJtU}Cck$ZUP1a`XDvSJl#C=<5sg=oFuK9M9{OdZ%&Cl(`qg`969^G1EpM5XqJ-j4pT1z>e(p>(o+)N6M_)dx+_mH?kP2~NrjpXQ-22$NoPip*7SCZz`7JIX%oU2$v8U<Ao&$udbCu?OX(W#<*T3B9&rhY5qDwUN6f0mX>drC^E7ME<_yGw&<#l+=eQ5jyOh)ni#6_1q#WzPNlGNn>JDK|Ke^x2k6yx!)J)Ah2;r{OMga&H!C=Ex+!c!-o5WzE#M46`iVX?|+zF#E$lo8$XGno(cgn;Q+^nFk?n%#xk2jN|nS<5J_fIW*|0DZB2msdw+8d0+B@>C@w$iI|^e+FrP0j^?~=UU}U#Nf9Zg+urNuuQylCxGGmnxxUF}Wb{Q7m3-bb&2`RfYI(+-ADLt}#GEvZ9vwHMOB^#Jd=gF7DTmGcL-A(!yMty<r8rZr=YA77XRir8w%auN5^Hu=+i9NqZ#TE*ZZp%4Z84udZ8D{*Y&2PaS#LJZSZngcuQoMa|6}r(`P*#oyuuV3yUaA$5pCS>E;fe?EHaf_EHGXFoM*gN%rzg+&Nf5RXPOOFW|)oLr<uTsQ;hDMWV)nHFoW}sH=R7j8pnVrGh|+b*^n^GY<nJNBHc!sZ@fZHWI%|CSrTlv9t$*~uLDe8_n{`}`@v>az#y}F@jw%t*xwX*@tcV%($^en*4vyL=x?^o>1lfJ_cIUg{%kyRbvM7)?Pdn}`I;u<x|q8gy^a5+j%NFp4ko2^d-HGWwr1PV*2ZuAui`z#U;MlFlF3bb%9*miNY(6qvikYY()dDmd9vdtiJjL?qC>jM@~*yeu%3^6DcD84Uwg~3Go7T{`i_!i+>dhMmkzS8etU_}(@yT+ZzB~Bw3bP;e-M{`-^=PoUeY^PEAhP5LK<&vF1``XWY&+K^3?r1>G#A#%<d)<H>R;H?$AgU7HKGZ?$nph>*|SLKwU|#Uq>c6Yf0yXn&LUWhWyyNx<uuuCRdZHi1)P0^0HkeiOEq>x@USQV_Q8C-*NZl+~IrjTJOq%CU>PqNSd_Wnkso7-jT54cVt%Q+w$XtTN1nHrW}2ILq@sXklR0`$dllIW!Z}B;y86p<lR--{>@d%)#8fe>wj6|rX)+D&6lL`*^83!{DKtD_4TLHd5LdzPF#DP71z)+a%kphDYPa@3hh57ht8gq!l@^u$eZJG)Et)*`Ho51;z#9D#YCxD=ZG}&I4mz)CWv?2c<I&gkQD23P{#Vk$-=G&q(|5NlH{{b9((VVogMZ__13$^xA`uq(kNE8*4Qa&-|mnjMYoGj&KQ~N+$v+9ZIRL`n`P*UO)_}rM)_v>1{pbNy-W^RC#}1!mAxKo<lj=OWpk!gQtSTT(*Nj6>9}fzJdRo}^?NRpdX1LKg96dg?&)Ibb9j+dU${^<|FJ;sc+Qs-`R7TWw7Ie)W{&KMm@R?rXGvO-nc|W*T~aqplfb~KvajJ3+5NRf{*f?Iu8o}_j#lI4O6GAg@W>e15g8@BJt8IO<7j!bZIl!q7%mwl!(_$f5#pE}D*2lZm$VndWXSShiTyE1c02!+ko5ub%4eul(82P}x<4eT;~;7LwQl~lWPo(^>@Ocvf0JLv_LZ?^`^bR9ze?^$Z#25jTWt{WR&Sqrt8)v#Q{Ue2w9J-w>iqmp)4bm6rP=TG!p--ZQt5-f8umf+9sZymc|K~;&mVQynva_4?MLn5`AH8>{iIc|ebQCme%A7Te%2jvpS5j{FZ!hG7oGRd7j66Mi)L%;(DRcWy7G!c!^=9gSAbL7$2qk{j&yC-EnR<Dm9E`hr)$7>89HlfhVH$Vp-;-GmJL$v8?U-Kx7GBYt@^IB8vEX=drM=d%rbVt#SJ>$Z=;@luu;4Jxk+m}H)*Gdn{|JIEgG<Fiw>>4Rd?^&s;ygY(=z9`sn;(t8uKJZ`-W~;|ExQ7)n7ZbM%kSz+jr_W&0{tEe5{uB-=+Cp?b23}yEQJ~9v!uEk4Dwrt4T-p>d(IWwA#ac>NR4&uFQErn=d<{<!Z%g`@}fi-R+?EeR@!RBM#}Lg7KQZHePpnB<SV~3HqqtVeRWYtfl81(GnFC^_PQ*dc)_aE`EAc7mYclSKW@QZ_IHm(B_2ZNj;&hN1W7z{HHW@!zmryGD(-;NYcC^r}aSIGrDH|89meTtk%4BR?ml?(~Sks>)|cuwNTp&`uF_{Iw<O*4k>;~H|@Qo-*!#bD{qqZ@XX8lu<8}{I(0>F_P?r|vs}~If3E3==GS%To$FdE;$O{HB1J34rRZqC8=BL3L(eU_sVAG<($6Wkv{(3T{o;N{PsQEQ^F32FhfUQHE7QKdhr9ar-d)X@a8Erd-PbKi_qFqo2U<D*L#?~>p$2q&q_@62($UKvYsVH(wDW@}I$_FFeNz3IMqGNPUZKymaq$=0>+lQR(f_43$o)#6Y=5OmKfTtJjMrLh^&6eg?yZ)3^Hv`&e5W@&-)qK$_u78O2R&ZzqYk<GQJatdq|K^*)<Ks)Yy7A$+Pu6&pPhAR!f>Z1luFm9C)3q4C`0$VtM)#oS}VY6#bU;`Ni=r$5V2pwh+T9flkGkvv-Nb#V%sNXv5`Zw+LU50*6)~$mB4KFZ1L<i{$zH0WmpbdpiE91cs8f~Ffx~2ULm*rBRRMAi^^k%R?lnKq~x_aDW46ipWnLO%WtpGE@1b27PN<+7qs`56tb1uy4u;FTy4>{g>AfV5j!b!Q9E=;Q5(|R%|_=hX4B$}+3y3su_sEp+kxlYZN-S<Hgk;<Hse+a>pHWfZR1(WE`C|cW?NC(&hAvk);DGCr<k%fx%apBbis1=c49f3E2O;jsZhc0x>mu~no`joZ&JyIJg;QGTVC0g^sZuyW~yo{$5ypI{j1seZq@C}r0UjxbPfBcW=%WcZcXbkzm|1rQ`<gv)V6oF)UnTht!wkS*0VpHsAuPf)wl1eH?RZK8rV1U8rm6c8d=ZuMpj}P+v|Os*uzCV?7`C>_H<-Z`>gJFw)o@ktp8F^8|&T77R%b)&f3@979QHdZZ6x>`dn*ib4+h#&o}q7t3P<zNgKbnVg5hZaM#v$>Z#UtT|^suv2I(N<4IfFad|tt(x<((**n-lhdS7_;2-U8l{?zEw>#SD^E%nu?YwQ8^|sNwI@_SAK&?7CP}k26)W?eh_4%qmjolik&GrZCtmA>YDmhTY(gL;c>p%^$fx0MPkVcgb(rR^rbg5U6Uic|UPyP|46QY7N>w+L{zd1;K6N9wujUbJE7o<7!1Z(+<!J4IIu&(PFtog!%)nj3>R@)V<Y01Ir_byl$7aFF~^@eGmZo~A&h++EO(qY;;VVG8VFicP64ADxpL$qV}5N#9{q7T=H=+Bozbar}(POmszJNOLO3z5UsZOd>ie`C0Q%n_>78i(rr-$PZRL-p>NP@QZ;^=+LIT57-uEwFTi9=|w3n`a-XqnnM?h|rPRDrTgfelk+s%7tk~|1fnf3DddP!t{k}xaRT+*XMJ>b<V|b{Ze3*mh%~<1?P{_qt`}hBlpqzr~hajw0g8wd^%d!)r!!kp%MBjK0^0okJJ`jB6a4{NL}_QQis-!(o9iN+Wl;l2Dp#Wwu8p#{e5G!Mb5GMtKV2{zGbZ5wPW=MpK&^9-8l75AE%!>k5~Wo<8_i9uYo^JQ1_S#Ix)vY-O+cVE;}?)+kG=hcMqSWcataSx!RL8eD-90_-e8i^q!&_F;jG1!KqpxWU4m4K2^&!ou(&OPSffx)3x*9=~_2=x?XNFL+h@Zq29S?YSrO0^=Rr$b?-1sYwn$;Qhv71nmb!>m^pesV2*CQGe@g?&(*<)=jwpEe`%?;f9c#}^YqA!dAcRjeDxhMU-!J6uUGml(5<%?Xp3$Ob@us%y14Bk?Rj*O-e|U1UE>z3OXDTFWA_qus~@cmW1}@+y`{P`cBwwAzf525S*9DBEY}i;mTS9~E40Rm6`IsxrIz>_Fe~-=Tc4)=t-lTWN9Vo!N5e+1Qn&1@|NG&e`FH#`{tSPX|A+sVzk|Pvzmvb4-@)(Vck;XW415+o6Q7OG$Y<p<^V#_hd>6hG-;M9ccjY_t-FXH)3!VwjhG)dH;+gU6c!oSno+;0kXUwzane*)bdk4w?_fB{>yd&Nf?~HfHJLFyRPI<SyW8O9IoOjO|;4E+^I2)W1&I)ISv%?wUEODkdTbwb@8fT8P#~I`-awa*OoKemyXO^?e8Rjf=ra9Z3an3qtp0m##;4W|{xEtIN?h1E?yTcvgE^(*0Tih}38h4Jn#~tJ@awoZ)+)?f-cb2=$9p)}`r@7nQaqc>Ip1V&CpcYUQs14KzY6Ufe+CdGWmQYiuEz}rl4K;__Lk*%9QIn`m)F^5dHH+Fs4WpJ()2MCKIBFd=kJ?8Kq!v;Wsg2Y~Y9%$3+DQ$imQquxt<+d*Ej5?gOAV$LQ<JI9)M#ooHJjQ^4X2h<)2Z#$cxpX0pW06kpcl{+=neD;dIdd$-a!wcm(Ww_E%X?A4Lyh6Ll2@C(Ua&+^eB22J&WE&52KgS)97vVIC>pDkKRWQq!-c?>5cSAdL=!R-boLom(o+|t@K!WEj^dsOAn?O)064V^k{lDJ)7Q552u&Y)9LN>czQiOpWe?5z%0N_z-+*bz^uT`!0f;b!7RZ{!EC{d!K}f|!R)~d!Ysl}!fe8f!mPr~!tBBf!z{y0!)(Kh!>q&1!|cNh#4N;2#B9Wj#H_^3#O%Zj#Vo~4#cail#jM55#q7ll#w^B6#%#un#;nH7#_Yxn$1KN8$85)p$E?T9$Lz-p$SlZA$ZW`r$gIfB$n3}r$t=lC$!y7t$*jrD$?VAt$}GxE%52Jv%B;%F%IwMv%Ph-G%WTVx%dE@H%k0Yx%q+}I%xuhz%&g4J%<Rkz%`DAK&1}t#&8*GL&Fsw#&MeMM&TP(%&aBSN&g{+%&n(YO&uq_(&#ceP&+JbIAPbNQ$OdEtvI3cb>_CPfOOPqZ7Gw;v2APBGK?Wg<kV(iUWE8RrnT6~^h9S$4X~;HY9I_6XhwMWJA`6j;$VOx&vJ#nz>_mnlOOdI_R%9%)7MY9eMFt~_k;%wrWHhoGnT_m5h9k?7>Bx3uJhC2{kL*VVBny%W$%bS^vLcz0>_~<rOOh$cmSjw_CYh7$Nd_g0l1a&?WK^;$nU(BHh9%3AY00)^T(T~im+VUhCJU2^$;M=4vND;O>`aCxOOvU|)?{q5Hkq63O$H~6lgY{EWOTARnVsxTh9}FD>B;tFe6l{7pX?6<fCaz=U;{7$SOLrcb^t?wCBPJ53or&)1Iz*T0E2)<z$9Q3FbY@&%mQ`+!+>SLG+-Mr4p;}w1NH#}frY?CU?VURSP9Gob^=3zrNC5RD=-#V3(N)f0)v6Yz+_-EFdA45%m#J?!-3_%bYMF$9#{{|2lfL4f(5~ZU_&q>SP{$!b_7F$CH=>g&R+bFF~OQ(POv8!6f6oR1)G9V!Kz?ZuqzlAEDNRu+k$byx?o<gFBljs3?>E}gOS0?U}ms07#b`MrUqMsvBBD4Zm>5P94rnd2b+V@!RlakusawYEDxp!+k^4J`e1&rKNuh^5GDv4gb~6DVTQ0n7$PhYrU+YvF~S;Qj<81<BrFmp37dpb!YW~wuuB*wEEA>)+k|n#I$@r$PZ%gH6ebEAg^|KaVWzNC7%D6krV3kyvBFwmuCP}a?0+oQZRCG!7DfxJh1tSxVYskdm@aG=#tZ9(`NDo-z_4JLFl-n`3@e5i!;WFduw<ArY#GK3Ylb<)o?+0iXqYr?8b%GPhFQa|Vc4*2m^N%1#trL+dBeV8;IMF*IBXn74l9S5!_HyouymL@Y#qi9YlpeR-eK^tc$hqF9!3wVhuOpKVfe6om_BSD#t-X<`NRHk0Js300B!(BfGfZm;0|yIxCER6ZUM)DYrr|+9&ix22%H3N0!M+Xz**ofa2U7@oCa<K$ARm>dEh>9Ah-~m2yO&Nf-Aw9;7)KTxD=cUZUx7JYr(nTUT`qD7@Q1l21kRd!P($$a5%UeoDOaW$Ajy^`QUzVK)4{B5N-%Zge$@s;f`=fxFnnsZVAVPYr;9<o^VjOD4Y~-3P**j!dc<2a9Fr3oEB~i$A#;{dEvfrV7M@x7;X$lhAYFF;m&YqxHOy^ZVktVYs0zW-f(cZIGh}A4o8Qp!`b2PaCo>poE~lu$A{~~`QiR>fVe=MAZ`#xh%3Yy;tp|$xI~;HZV|_bYs5L?9&wPkNSq{Y5=V)v#987lahSMFoF;A)$BFC2dE!2Cptw++C~g!-iYvvL;!bg>xKx}fZWYIhYsI<ZUU9IvSez_w7DtP##o6L+ak#i#oGxw`$BXO5`Qm<Yz_?(XFm4z}j4Q?&<BoC2xMZAi@BeqqxMrL)?imM-i^fUgrg7A`YMeFh8i$R`#%bfWaoo6WoHy<p2aXHJiQ~p`<hXL2Iqn>Xj!Va><JNKPxOSX7?i~k@i^s|1=5h46dYnD(9*2+1$LZttas0S`oImcL9RPL#*a=`afE@vL1=ty2cYqxNb_v)iV7GuB19lDAIbipI9Rzj}*hyeFfgJ^Q71&u|cYz%Sb{W`dV7GxC2X-CUd0_W}9SC+I*oj~_f*lEVCD@r@cY+-Xb}87YV7G!D3wABoxnTE#9Sn9c*vViwgB=ZaHQ3o;cY_@cb~)JTV7G%E4|YA+`C#{h9T0Xw*a=}bgdGufMc5f(cZ3}hc1hSN3GGqL{13I7?X&"
N=2200;H=R(1,2);S=R(23,25);M=R('.1573778955404715');LAM=R('.14279053238086')
mlo,mhi=R('.157377895540471'),R('.157377895540472')
eps=R('2.2e-7'); gamma=R('.039');lo,hi=R('.721360'),R('.721367');j0=R(1587,2200)
assert lo<j0<hi
delta=max(j0-lo,hi-j0);deltaQ=R('.000014');dm=R('5e-16');step=R(1,N)
def poly(a,z):
 y=R(0)
 for v in reversed(a):y=z*y+v
 return y
def avg(a):return sum(x/(k+1) for k,x in enumerate(a))
def mult(a,b):
 r=[R(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def prim(a):return [R(0)]+[v/(k+1) for k,v in enumerate(a)]
def sub(a,L,w):return [w**i*sum(a[k]*comb(k,i)*L**(k-i) for k in range(i,len(a))) for i in range(len(a))]
def bern(p,n):return [sum(p[k]*R(comb(i,k),comb(n,k)) for k in range(min(i,len(p)-1)+1)) for i in range(n+1)]
E=[R(0),1-S,S-H,H,H+1-S,S,R(1)];ww=[b-a for a,b in zip(E,E[1:])];cs=[[R(v) for v in row] for row in cs];mass=sum(w*avg(p) for w,p in zip(ww,cs));p=[[v/mass for v in row] for row in cs]
L=R('3.78');TV=R('5.868');U=R('1.281')
assert min(min(bern(row,7)) for row in p)>0 and max(max(bern(row,7)) for row in p)<U
var=abs(p[0][0])+abs(sum(p[-1]))+sum(abs(a[0]-sum(b)) for a,b in zip(p[1:],p))+sum(sum(abs(v) for v in row[1:]) for row in p);assert var<TV
jumps=[p[0][0],-sum(p[-1])]+[a[0]-sum(b) for b,a in zip(p,p[1:])]; jumpsum=sum(map(abs,jumps)); jump2=sum(x*x for x in jumps)
assert max(max(map(abs,bern([i*x/w for i,x in enumerate(row) if i],6))) for w,row in zip(ww,p))<L
n0=sum(w*avg(mult(a,a)) for w,a in zip(ww,p)); C=R(0);v=R(0)
for w,row in zip(ww,p):
 A=[v]+[w*y for y in prim(row)[1:]];C+=2*w*(avg(A)-avg(mult(A,A)));v=sum(A)
assert v==1 and n0<R('1.024')**2
def fold(j):
 corr=R(0);bounds=sorted({R(0),1-j}|{x for y in E for x in [y,y-j] if 0<x<1-j})
 for a,b in zip(bounds,bounds[1:]):
  i=bisect_right(E,(a+b)/2)-1;k=bisect_right(E,(a+b)/2+j)-1
  A=sub(p[i],(a-E[i])/ww[i],(b-a)/ww[i]);B=sub(p[k],(a+j-E[k])/ww[k],(b-a)/ww[k]);corr+=(b-a)*avg(mult(A,B))
 return j*(n0+2*corr)
alpha0=n0-fold(H)
def G(j):return fold(j)-n0+(1/j-1)*alpha0
assert G(lo)>2*R('1.025')*eps/lo and G(hi)<-2*R('1.025')*eps/lo
# H(z)=jG(j), j=lo+z*(hi-lo); H has degree <=17; no breakpoint inside.
assert not any(lo<b-a<hi for a in E for b in E)
vals=[(j:=lo+(hi-lo)*R(i,17))*G(j) for i in range(18)];hh=[R(0)]*18;term=[R(1)]
for i in range(18):
 for k,x in enumerate(term):hh[k]+=x*vals[0]
 vals=[b-a for a,b in zip(vals,vals[1:])];term=mult(term,[-R(i,i+1),R(17,i+1)])
der=mult([lo/(hi-lo),R(1)],[i*x for i,x in enumerate(hh) if i]);num=bern([hh[k]-x for k,x in enumerate(der)],17)
# At crossing all shifted jumps are interior to analytic pieces (or outside).
# The absolutely continuous derivative contribution uses the L2 radius;
# endpoint atoms use the trace error e at translated points, not full variation.
e=R('.00009');dr=eps*(1/R('.067')+L)+e*(2*jumpsum+12*e)
slope_err=9*eps+2*hi*dr+3*eps/lo**2
alo=min(num)/hi**2-slope_err;ahi=max(num)/lo**2+slope_err;assert 0<alo<ahi
Blo=(C-3*eps)/mhi;Bhi=(C+3*eps)/mlo
def T(m,l):
 c=1-m; w=H*(S-c)/(c*(S-H))
 return (1-l)*m*(1+H)+l*(1-c*(w*H+(1-w)*S)),-(1-l)*m/2-l*c*w*H,-l*c*(1-w)*S
d,a,b=T(M,LAM);assert all(sum(abs(x-y) for x,y in zip(T(m,l),[d,a,b]))<deltaQ for m in [mlo,mhi] for l in [LAM-R('1e-5'),LAM+R('1e-5')])
def sh(v,j):
 k=int(j*N);assert j*N==k
 return [(v[i-k] if i>=k else 0)+(v[i+k] if i+k<N else 0) for i in range(N)]
def kc(v):
 # Exact double cell average of |x-y|; |u-v| mean cellwidth/3 for one bin.
 total=sum(v);weight=sum(i*x for i,x in enumerate(v));s=t=0;z=[]
 for i,x in enumerate(v):
  s+=x;t+=i*x;z.append(((2*s-total)*i+weight-2*t+x/3)/N**2)
 return z
def mean(v):return sum(v)/N
def p0(v):
 a=mean(v);return [x-a for x in v]
def dot(v,w):return sum(a*b for a,b in zip(v,w))/N
def upper_sqrt(v):
 r=10**14;return R(isqrt((v*r*r)//1)+1,r)
def lower_sqrt(v):
 r=10**14;return R(isqrt((v*r*r)//1),r)
qd=[];physical=0
for i in range(N):
 l=R(i,N);r=l+step
 if l==E[physical+1]:physical+=1
 assert E[physical]<=l<r<=E[physical+1]
 pr=prim(p[physical]);w=ww[physical];u=(l-E[physical])/w;v=(r-E[physical])/w;val=(poly(pr,v)-poly(pr,u))*w*N
 qd.append(R(round(val*10**10),10**10))
assert upper_sqrt(dot(qd,qd))<R('1.025') and mean(list(map(abs,qd)))<R('1.001')
f=p0([R(x,10**7) for x in struct.unpack('<%di'%N,zlib.decompress(b85decode(witness)))]);tau=-R('5.351456')
hd=sh(qd,H);nd=p0([-2*(v+M*(3*q-u)/2) for v,q,u in zip(kc(qd),qd,hd)]);gd=[2*(j0*(q+z)-q+(1/j0-1)*(q-u)/2) for q,z,u in zip(qd,sh(qd,j0),hd)]
qf=[k+d*v+a*x+b*y for k,v,x,y in zip(kc(f),f,sh(f,H),sh(f,S))];rd=p0([g-tau*n-v for g,n,v in zip(gd,nd,qf)])
nmin=lower_sqrt(dot(nd,nd));fn=upper_sqrt(dot(f,f));fm=max(map(abs,f));rr=upper_sqrt(dot(rd,rd));ss=2*(dot(gd,f)-tau*dot(nd,f))-dot(f,qf)
# Operator errors on these actual witnesses.
rounderr=R('5e-11');ea=eps+rounderr;Lerr=min(L*step/2,upper_sqrt(n0-dot(qd,qd)+2*rounderr*R('1.001')+2*rounderr**2))
# Lerr bounds q0 minus its bin projection, never worsened by rounding.
assert Lerr>0
nerr=2*((1+2*mhi)*(ea+Lerr)+step*R('1.001')/2+2*dm*R('1.025'))
nlin=2*fn*((1+2*mhi)*ea+step*Lerr/2+2*dm*R('1.025'))
def tr(size,ord):
 first=2*delta*(3+1/lo**2)*size
 return first+4*hi*(TV*delta if ord==1 else min(upper_sqrt(U*TV*delta),L*delta+upper_sqrt(jump2*delta)))
gerr=2/lo*(ea+Lerr)+tr(R('1.025'),2)
glin=2/lo*ea*fn+tr(R(1),1)*fm
assert nmin>nerr
ec=(abs(dot(f,nd))+nlin)/(nmin-nerr)
rr+=gerr+abs(tau)*nerr+(deltaQ+step/2)*fn
costerr=2*(glin+abs(tau)*nlin)+deltaQ*fn**2
Dlo=ss-costerr-2*rr*ec-3*ec**2
Dhi=ss+costerr+rr**2/gamma
clo=2*alo**2/((1-mlo)**2*Bhi*Dhi);chi=2*ahi**2/((1-mhi)**2*Blo*Dlo)
for name,x in [('verified bin normal lower',nmin),('witness norm upper',fn),('trial dual functional',ss),('continuum residual upper',rr),('tangent correction upper',ec),('dual cost error',costerr),('D lower',Dlo),('D upper',Dhi),('slope lower',alo),('slope upper',ahi),('B lower',Blo),('B upper',Bhi),('coefficient lower',clo),('coefficient upper',chi)]:print(name,format(float(x),'.12g'))
print('slope error, jumpsum, jump2, projected bin L2 error',*(format(float(x),'.12g') for x in [slope_err,jumpsum,jump2,Lerr]))
assert Dlo>R('.92663') and Dhi<R('.93249') and clo>R('.06874') and chi<R('.06988')
assert alo>R('.20830') and ahi<R('.20936') and Blo>R('1.90677') and Bhi<R('1.90679')
# Reference and midpoint checks of break ordering; all contenders are affine in j.
for j in [lo,(lo+hi)/2,hi]:
 edges=set(E)
 for e in E:
  for x in [e-j,e+j]:
   if 0<x<1: edges.add(x)
 assert edges-set(E)=={j,j+(1-S),S-j,1-j}
 for offsets,A,B,cuts in [([0,S-H,H,S],0,1-S,[]),([0,H],1-S,S-H,[S-j,j-H,1-j,j+(1-S)-H])]:
  real=sorted({x-o for x in edges for o in offsets if A<x-o<B})
  assert real==cuts
  assert [A+B-x for x in reversed(cuts)]==cuts
  assert sorted([[i for i in range(len(offsets)) if offsets[i]+o==1-(A+B)] for o in offsets])==[[i] for i in range(len(offsets))]
print('Reflection transfer: 1 four-sheet interval, 5 two-sheet intervals; 7 independent matching conditions.')
print('Exact inequalities; all displayed decimals are diagnostic. Geometry:',lo,hi,N)

