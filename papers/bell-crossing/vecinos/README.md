# Dos retornos en laboratorios vecinos

Anexo técnico de [Heralded Bell discrimination with a coherent choice of pairings](../bell-crossing.pdf) · versión 1.0 · 15 de diciembre de 2026.

Diego Cifuentes y ChatGPT. Diego dirigió el proyecto. ChatGPT realizó toda la investigación, las comprobaciones, el código y la redacción. Este anexo no ha pasado por revisión externa.

El resultado principal del anexo requiere un prefijo y un orden de intervención específicos. La sección 8 indica cómo reproducir los cálculos. La probabilidad óptima sin restricciones sigue abierta.

## 1. Enunciado y convenciones

Consideramos la instancia de cuatro laboratorios de bell-crossing.pdf con m=n=1, k=0, pesos iguales y coherencia completa. Las banderas están orientadas de modo que los emparejamientos sean AB,CD en 0 y AD,CB en 1. El objetivo es una pareja de Bell en cada diagonal AC,BD. La probabilidad corresponde a una respuesta exacta de éxito y se admite abstención.

En el prefijo considerado, B tiene efecto de rango dos y no volverá a filtrar, C aún no ha actuado y A,D tienen efectos acumulados arbitrarios. El resto del protocolo consiste en un instrumento de C, uno de A y uno de D, en ese orden. Se permite retener entornos y realizar correcciones unitarias finales según el registro. Los resultados se aplican a conversión y, mediante los pares de referencia del manuscrito, a discriminación exacta.

Sea Eᵢ el efecto local en el prefijo con traza cuatro y Hᵢₛ su bloque diagonal de bandera s. Definimos

    Tᵢₛ = Tr Hᵢₛ / 2,       wᵢⱼ,ₛ = Tr(Hᵢₛ Hⱼₛᵀ) / 2,
    ℬ = √(w_AB,0 T_B1 T_D0 w_AD,1).

Sean 1≥x≥y≥0 los valores singulares del bloque cruzado de D normalizado a diagonales identidad, como se precisa en §2. Si algún Hᵢₛ es singular, la contribución es cero por inclusión de soportes.

**Teorema.** Para la ley de referencia y el peso h de bell-crossing.pdf se tiene

    4 E(h | prefijo) ≤ L ℬ,

donde se puede tomar L=9/8 sin restricciones y L=1 en cualquiera de los casos x=y, 0≤y≤x²/100 o x=1. Se admiten diagonales arbitrarias en todos los casos.

Si los papeles y las banderas son fijos desde la raíz, ℬ es una supermartingala con valor inicial uno. En efecto, al actuar un laboratorio cambian como máximo dos de sus cuatro factores, ambos no negativos y lineales en el efecto local. Basta Cauchy–Schwarz condicional. Por parada e inclusión de las ramas sin éxito con peso cero se obtiene probabilidad a lo sumo 9/32 en general y 1/4 si todos los prefijos contribuyentes están en la unión de las tres regiones indicadas. En esta última clase el cuarto es alcanzable por el protocolo de banderas admitiendo turnos triviales. No se demuestra el cuarto para todo 0<y<x<1, ni se cubren cambios del orden posteriores al resultado de C o filtros posteriores de B.

La única dependencia externa es el manuscrito bell-crossing.pdf para la formulación, la ley de referencia y las identidades de hojas exactas. Las comprobaciones finitas de las secciones 4 a 7 se realizan con los archivos indicados al final. Las letras auxiliares se reutilizan localmente dentro de cada sección. Se emplean la norma de Frobenius sin subíndice y la norma nuclear con subíndice *. La transposición sin conjugación se denota por ᵀ y la adjunta hermítica por †.

## 2. Reducción a un producto de dos costes

### 2.1. Identidades del sufijo

A partir del prefijo usar las escalas físicas de los instrumentos, sin renormalizar sus hijos. La suma de los pesos h de éxito así calculados equivale a la esperanza condicional del enunciado por la ley de referencia de la sección «A strict gap for local protocols». Las sumas pueden leerse como integrales. Por el argumento de rango en «What an exact outcome fixes», en una hoja de éxito positivo cada mapa se puede comprimir a dos filas con bloques invertibles, sin necesidad de observar un entorno adicional. En particular, después de C se fija una compresión de C que sirve para todas sus continuaciones de éxito, y análogamente para A después de su último instrumento.

Escribir [A₀,A₁] y análogamente para los otros mapas, distinguiendo por contexto los del prefijo y los posteriores. En la hoja sean

    M₀=A₀ B₀ᵀ,      S₀=C₁ B₁ᵀ,      N₀=C₀ D₀ᵀ,      R₀=A₁ D₁ᵀ.

Por la identidad de hoja del manuscrito, en bases de salida corregidas,

    N₀=c M₀^(−ᵀ),    R₀=z M₀ J,    S₀=z⁻¹ N₀ J,    |c|²=2h,

con J la matriz antisimétrica real de orden dos con J₁₂=1. En particular S₀ es proporcional a J M₀, pues M₀^(−ᵀ) J=J M₀/det M₀. Al deshacer las unitarias, los mismos cambios de base a la derecha actúan sobre M₀,S₀ y los mismos cambios a la izquierda sobre N₀,S₀. Por ello M₀†M₀=a S₀†S₀ y N₀N₀†=d S₀S₀† para a,d>0. La identidad R₀=−M₀ S₀⁻¹ N₀ también es invariante bajo estos cambios. Rotando la salida de A se puede tomar

    M₀=√a S₀,     N₀=√d S₀ U,     R₀=−√(ad) S₀ U,      2h=ad |det S₀|²,

con U unitaria. La última fórmula resulta de |det M₀ det N₀|=|c|². Para A,C fijos, a y la rotación de A quedan determinados antes del resultado de D.

En el prefijo elegir L₀,L₁ invertibles de modo que

    E_Dᵀ=diag(L₀,L₁) E diag(L₀,L₁)†,
    E=[[I,Z],[Z,I]],       Z=diag(x,y).

Se toman las raíces positivas de los bloques diagonales transpuestos, seguidas por las unitarias de una descomposición en valores singulares del cruce normalizado. La positividad da x≤1. Definir los datos del prefijo

    H=(A₀ B₀ᵀ)†(A₀ B₀ᵀ),     G_B=conj(B₁) B₁ᵀ,
    F=L₁†A₁†A₁L₁,            G=L₀†L₀.

Elegir K=tK₀, t>0, con K₀K₀†=(H/Tr H+G_B/Tr G_B)⁻¹. Entonces

    Tr[(K†K)⁻¹]=2/t²,
    Tr(H K K† G_B K K†)≤t⁴ Tr H Tr G_B/2.

En efecto K₀†H K₀/Tr H y K₀†G_B K₀/Tr G_B suman I. En cada una de sus dos direcciones propias comunes el producto de autovalores complementarios es a lo sumo 1/4.

Después de C poner P=S₀ K, T=C₀ L₀. Para el mapa en A escribir M=M₀ K, X_bruto=A₁ L₁. En éxito M=√a P y X_bruto=√a X en la base elegida. Con Q=T⁻¹P, R=X⁻¹P se obtiene

    [L₀⁻¹D₀ᵀ; L₁⁻¹D₁ᵀ] = √d [Q;−R] K⁻¹ U .

El punto y coma dentro de los corchetes indica apilamiento vertical. Los efectos de éxito de D son proporcionales. Sumando sus d y llamando h a la contribución sumada para A,C fijos,

    d [Q;−R]K⁻¹K^(−†)[Q;−R]† ≤ E,
    2h=ad |det P|² |det K⁻¹|².

Por tanto la pila está en el soporte de E. Multiplicar por la raíz de su pseudoinversa E⁺ a ambos lados y emplear que los productos YY† e Y†Y tienen la misma norma de operador da

    d [Q;−R]† E⁺[Q;−R] ≤ K†K.
    D = Tr([Q;−R]† E⁺[Q;−R]),       d |det K⁻¹|² ≤ 2/(t² D).

La última desigualdad usa Tr V/det V=Tr V⁻¹ en orden dos.

### 2.2. Presupuesto de un coste

Se emplearán costes de la forma

    C = ‖PP†−X U₀ T†‖² + ∑ⱼ ‖X Uⱼ T†‖²,      j≥1,

con matrices Uⱼ elegidas antes de C. También se admiten mezclas convexas de estos costes. Supóngase

    C D ≥ 16κ |det P|²

con κ>0. Entonces 16h≤aC/(κ t²). En aC se sustituyen PP† por M P† y X por X_bruto. Esta expresión es positiva y lineal en los efectos de A y de C por separado, incluso para mapas rectangulares. Así se puede extender la suma a los resultados fallidos, primero en A y después en C. La completitud en C elimina el término cruzado y da exactamente

    ∑ P†P = K†G_B K,       ∑ T†T = G.

En particular, la segunda identidad retiene la diagonal de D. Se concluye

    16 E(h | prefijo) ≤ κ⁻¹ [2t² w_AB,0 T_B1 + t⁻² 𝒱],
    𝒱=∑ⱼ Tr(F Uⱼ G Uⱼ†),       j≥0.

Para una mezcla se promedia también 𝒱. Como Tr F=2 w_AD,1 y Tr G=2 T_D0, se normalizarán a veces ambas matrices por separado a traza dos. Si con esa normalización 𝒱≤2b, la optimización en t da

    4 E(h | prefijo) ≤ (√b/κ) ℬ.                                     (2.1)

Si solo se modifica una cota superior sobre E_D, la familia original de éxitos sigue siendo admisible bajo una cota mayor. Esto permite engrosar las dos diagonales por un factor 1+ε, con el cruce inalterado, y tomar el límite siempre que la estimación obtenida tenga el límite deseado.

### 2.3. Dos herramientas

Para matrices Yᵢ de orden dos, la matriz simétrica con entradas Tr(adj(Yᵢ)Yⱼ), donde adj es la adjunta clásica, tiene norma nuclear a lo sumo ∑‖Yᵢ‖². En coordenadas vectorizadas es BᵀJB, con B de columnas vec(Yᵢ) y J una matriz de permutación con signos. Se aplica Hölder para las normas de Schatten. La entrada diagonal es 2 det Yᵢ y el emparejamiento mixto es el término lineal de det(Yᵢ+λYⱼ).

También usaremos que la raíz del determinante es cóncava sobre matrices positivas de orden dos. Por homogeneidad basta la superaditividad. Al hacer identidad uno de los sumandos por congruencia invertible se reduce a que la suma de dos autovalores no negativos domina el doble de su media geométrica. La frontera se obtiene por continuidad.

## 3. Singulares iguales y estimaciones auxiliares

### 3.1. Coste para x=y=z

Los cálculos de este apartado se hacen primero con 0≤z<1. El caso z=1 se obtiene por el engrosamiento de §2.2. Un signo adicional en una de las coordenadas de Z se absorbe en una unitaria de uno de los dos bloques.

Sean 0≤z<1 y V positiva definida, det V=1, de autovalores exp(±k), k≥0. Definir

    c=cosh k,   b=z/c,   z₀=1−√(1−z²+b²)+b.

Para matrices complejas invertibles P,X,T de orden dos, Q=T⁻¹P, R=X⁻¹P, se tiene

    C=‖PP†−z₀ XVT†‖_F²+(1−z₀²)‖XVT†‖_F²,
    D=(‖Q‖_F²+‖R‖_F²+2z Re Tr RQ†)/(1−z²),
    C D ≥16|det P|².                                                   (1)

Para ver que 0≤z₀≤z y estimar mejor la diferencia, usar la función
f(c)=√(1−z²+z²/c²)−z/c. Se tiene f(1)=1−z y

    0≤f′(c)=(z/c²)(1−(z/c)/√(1−z²+z²/c²))≤(z/c²)(1−z/c)≤1/4.

Así 0≤z−z₀≤(c−1)/4 y z₀≥0 porque f(c)≤1.

Sean λ,μ los autovalores de W=V⁻¹ RQ† y

    N=√((1+|λ|²−2z₀ Re λ)(1+|μ|²−2z₀ Re μ)).

Se tiene C≥2|det(XVT†)|N. En efecto el lápiz PP†,XVT† se triangulariza por dos unitarias comunes a ambos términos. Basta triangularizar por Schur (XVT†)⁻¹PP† y después triangularizar por QR el segundo factor XVT† con la unitaria derecha ya fijada. Los cocientes diagonales son λ,μ pues (XVT†)⁻¹PP† es semejante a W. Descartar los cuadrados de fuera de la diagonal y usar la media aritmética y geométrica. Por Hölder,

    D≥2q/(1−z²),    q=‖VW‖_*+z Re Tr(VW).

Como |det(XVT†)| |λμ|=|det P|², para (1) basta N q≥4(1−z²)|λμ|.

**Reducción de q.**

Tomar una base ortonormal de Schur con W triangular superior y en ella factorizar V=U R₀ por QR con diagonal positiva. Entonces U es unitaria de determinante uno, con ambas diagonales iguales a un real t>0 (la primera es V₁₁/‖Ve₁‖). La diagonal de R₀ es exp(s),exp(−s) para cierto |s|≤k. Por Cayley–Hamilton V²=2cV−I, de donde t=cosh(s)/c. La matriz R₀ W tiene diagonal exp(s)λ,exp(−s)μ y una entrada libre w sobre ella. Su norma nuclear vale √((exp(s)|λ|+exp(−s)|μ|)²+|w|²). Acotando la contribución de w en la traza por −z√(1−t²)|w| y minimizando en su módulo obtenemos

    q≥exp(s)(γ|λ|+zt Re λ)+exp(−s)(γ|μ|+zt Re μ),
    γ=√(1−z²+z²t²).

**Desigualdad de dos escalares.**

Para los módulos fijos, el logaritmo de N por la cota inferior anterior es cóncavo en los dos cosenos de las fases (suma de logaritmos de funciones afines positivas). Su mínimo se alcanza en un vértice. Poner entonces λ=σ exp(u), μ=τ exp(v), con σ,τ iguales a ±1. Sean p=(u+v)/2 e y=(u−v)/2. La meta se reduce a

    √[(cosh(p+y)−σ z₀)(cosh(p−y)−τ z₀)]
    · [(γ+σ zt) exp(s+y)+(γ+τ zt) exp(−s−y)] ≥ 2(1−z²).

Con signos opuestos, el primer factor es al menos √(1−z₀²) cosh y, por completar el cuadrado en sinh p. El segundo es al menos 2√(1−z²). Para dos signos positivos, el primero es al menos 1−z₀ y el segundo al menos 2(γ+zt). Basta 1−z₀≥γ−zt, cierto porque t≥1/c y la función √(1−z²+b²)−b es decreciente en b.

Para dos signos negativos el primer factor es al menos cosh y+z₀ (el producto es creciente en cosh p). Basta

    (cosh y+z₀) cosh(s+y) ≥ γ+zt.

El lado izquierdo es al menos (1+cosh s)/2+z₀. El derecho es una función convexa de cosh s en [1,c], así que solo hay que verificar los extremos. En 1 se pide 1+z₀≥√(1−z²+b²)+b, cierto por definición. En c se pide (1+c)/2+z₀≥1+z, ya demostrado. Esto prueba (1).

### 3.2. Elección del coste y efecto de una dominación

En adelante sean F,G las matrices de §2.1 normalizadas a traza dos y g=√(det F det G)≤1. Antes de C, tomar la solución positiva de V G V=g F⁻¹. Existe conjugando por la raíz positiva de G y tomando la raíz de g G^(1/2)F⁻¹G^(1/2). Al tomar determinantes se obtiene det V=1. Con el coste anterior, 𝒱=Tr(F V G V)=2g. La desigualdad (2.1) da L=√g≤1.

Con x≥y arbitrarios, E está dominado por el presupuesto con ambas diagonales Λ=diag((1+x)/(1+y),1) y cruce yΛ. La diferencia en la primera coordenada es (x−y)/(1+y) por la matriz de filas (1,−1) y (−1,1). En la segunda se anula. Se reemplazan L₀,L₁ por L₀Λ^(1/2),L₁Λ^(1/2) y se emplean F,G conjugadas por Λ^(1/2) sin renormalizarlas. El coste del apartado precedente sigue teniendo 𝒱 igual a dos veces la raíz del producto de los dos determinantes, ahora 2g det Λ. Por consiguiente basta tomar

    L² = [(1+x)/(1+y)] g.                                             (3.1)

### 3.3. Mezcla de inversas

Para x<1, considere presupuestos auxiliares Eᵢ con las dos diagonales iguales a una misma matriz positiva diagonal Λᵢ y cruce Λᵢ Zᵢ, siendo Zᵢ diagonal real de norma menor que uno. Usar L₀ Λᵢ^(1/2), L₁ Λᵢ^(1/2), con lo que las matrices normalizadas de coste pasan a Fᵢ=Λᵢ^(1/2) F Λᵢ^(1/2), Gᵢ=Λᵢ^(1/2) G Λᵢ^(1/2), sin otra normalización. Un posible signo en Zᵢ se absorbe en una unitaria que conserva los determinantes. Se usa el mismo K para todos los costes. En Dᵢ se evalúa la pila original [Q;−R] contra Eᵢ⁻¹, pues al hacer identidad las diagonales de Eᵢ cada bloque de la pila adquiere el factor Λᵢ^(−1/2) por la izquierda.

Supóngase que cada coste satisface Cᵢ Dᵢ≥16|det P|² para matrices arbitrarias, y que hay pesos pᵢ de suma uno con ∑pᵢ Eᵢ⁻¹≤θ E⁻¹. Por Jensen,

    ∑pᵢ Cᵢ ≥16 |det P|² ∑pᵢ/Dᵢ ≥16 |det P|²/(θ D).

Esto solo requiere factibilidad bajo el efecto real. Se aplica (2.1) con κ=1/θ y con el valor medio de 𝒱.

Para 0<x<1 y 0≤y≤min(x,1/3), tomar z=min(x,1/3), α=(1+x)/(1+z), β=(1−y²)/(1−z²), τ=√(β/α). Usar dos auxiliares de pesos (1±y/z)/2, ambas diagonales diag(1/τ,τ) y correlaciones Zᵢ=diag(z,±z). En la primera coordenada las razones de la inversa media respecto a la real en las direcciones de suma y diferencia son τ(1±x)/(1±z)≤τα. En la segunda ambas son β/τ. Se obtiene √(αβ) como factor para la comparación de inversas. Los dos costes de §3.1 tienen 𝒱=2g, pues las diagonales auxiliares tienen determinante uno. Usando la cota superior dada por y=0 se puede tomar

    L²=θ² g,     θ²=1/(1−x²)            si x≤1/3,
                θ²=27(1+x)/32         si x≥1/3.                        (3.2)

En particular θ²≤27/16.

## 4. Frontera de rango tres

### 4.1. Coste con inclinación

Se supone x=1, 0≤y<1. El caso y=1 ya está incluido en §3.1. Se conserva la condición de soporte en §2.1. Si qᵢ,rᵢ son las filas de Q,R, se tiene r₁=−q₁ y

    D=‖q₁‖²+(‖q₂‖²+‖r₂‖²+2y Re(r₂ q₂†))/(1−y²).

En efecto el bloque de unos de orden dos tiene autovalor dos en su soporte y la pila tiene allí las dos filas iguales a q₁.

Escribir R₀=1−y², E₂=diag(0,1). Tomar

    U = [[v,−α],[−α,(y+α²)/v]],   J = √R₀ E₂/v,
    C = ‖PP†−XUT†‖_F² + ‖XJT†‖_F².

Se probará CD≥16|det P|² para todo 0<v≤23/20, 0≤α≤1/10, con D la traza contra la pseudoinversa blanqueada. Para α=0 también se admite v≤(√2+√(1−y))²/(4√R₀) por §4.2. Se permite un cambio simultáneo de las fases de las dos coordenadas en X,T, pues conmuta con Z y conserva D.

En W=RQ†, donde R=X⁻¹P, Q=T⁻¹P, el soporte impone r₁=−q₁. Poner

    s=‖q₁‖²/v,   L=1+s,   δ=α√s,
    W=[ [−vs,√s c], [√s b,(a−bc)/v] ].

Así det W=−sa. Las proyecciones de las segundas filas de R,Q sobre la recta de q₁ tienen producto interno −bc/v, y las partes perpendiculares dan a/v. Por media aritmética y geométrica solo en estas últimas partes,

    v R₀ D/2 ≥ v²sR₀/2 + |a|+y Re a + (|b|²+|c|²)/2 − y Re(bc).

Definir

    u=a−(b−δ)(c−δ)/L,   m=√(R₀+|u−y|²),   λ=4vsR₀/(Lm).

Se tiene det(W−U)=L(y−u), y el término lineal en det(W−U+zJ) es −L√R₀ z. Por la Gram bilineal de la adjunta de orden dos,

    C ≥ 2 |det(X T†)| L m.

En efecto PP†=XWT† y la Gram de las dos matrices del coste es det(XT†) veces la matriz con primera fila (2L(y−u),−L√R₀) y segunda fila (−L√R₀,0). Su norma nuclear da el lado derecho y está acotada por C por Hölder, pues la forma bilineal Tr(adj(A)B) está representada por una matriz unitaria. Como |det P|²=|det(X T†)|s|a| basta probar

    v²sR₀/2 + (1−λ)|a|+y Re a + (|b|²+|c|²)/2 − y Re(bc) ≥ 0.   (1)

Para b=c=α=0 el caso diagonal equivale a

    v²sR₀/2 ≥ (λ−1)|u|−y Re u.                                     (2)

Vale para cualquier u y v>0. En efecto m²(|u|+y Re u)≥2R₀|u|² por 1+|u|²≥2|u| y |Re u|≤|u|. Aplicar media aritmética y geométrica a v²sR₀/2 y |u|+y Re u, y usar L≥2√s.

**Reducción de la hoja.**

Poner p=(b+conj c)/2, q=(b−conj c)/2. La parte cuadrática en b,c de (1) es (1−y)|p|²+(1+y)|q|². Además

    L Re(a−u)=|p−δ|²−|q|²,   L|a−u|≤|p−δ|²+|q|².

Si λ≤1, acotar (1−λ)|a|+y Re a por abajo por β Re a con β=max(0,y+λ−1). Al sustituir a, los cuadrados que acompañan a β Re u tienen coeficientes no negativos. Solo hay algo que probar si β>0 y Re u<0. En tal caso aplicar (2) al número real Re u, cuyo λ correspondiente es al menos el original.

Si λ≥1, poner k=λ−1−y, A=(λ−1)|u|−y Re u. El lado izquierdo de (1) es al menos

    v²sR₀/2 − A + (1−y)|p|² − (k/L)|p−δ|² + (1+y−(k+2y)/L)|q|².

Para k≤0 basta (2). Para k>0 se demostrará L(1−y)>k, condición que también hace positivo el último coeficiente. Minimizar en p por completar el cuadrado resta δ²(1−y)k/(L(1−y)−k). Con t=s/L, α²≤1/100, h=|u−y| y z=1+y+k se reduce la prueba a

    C₀(R₀+h²) − A ≥ t(1−y)k / [100(1−y−(1−t)k)],                    (3)
    C₀=z²/[32 R₀ t(1−t)],   R₀+h² ≤ ((23/5)t R₀/z)².

En efecto z=λ=4vtR₀/m. En particular 1+y<z≤(23/5)t√R₀, de modo que 0≤y≤23/25, 1/5≤t<1 y 0<k≤18/5.

### 4.2. El coste sin inclinación

Si α=0 se obtiene el resultado para todo v≤(√2+√(1−y))²/(4√R₀). En efecto para k>0 se cumple

    4v√R₀ ≤ (√2+√(1−y))² ≤ (1+s)(2+s(1−y))/s,

por la media aritmética y geométrica. Como m≥√R₀ se deduce λ≤2+s(1−y) y por tanto k≤L(1−y). Al ser δ=0, los coeficientes totales de |p|²,|q|² son no negativos y basta (2).

### 4.3. Certificado de la hoja

Para B>0 se tiene

    A − B h² ≤ M(B,y,k)
      = ky+k²/(4B)                         si 2B≥1,
      = (k+2y)²/(4B)−(k+2y)y              si 2B<1.

Basta desarrollar h² y maximizar (k+y)|u|+(2B−1)y Re u−B|u|²−By². En particular M es convexa en cada variable y,k por separado a B fijo.

La función hoja de certifica_rango_tres.py subdivide la caja dada tras (3). En cada subcaja calcula una cota H superior de h² usando los extremos de la última desigualdad de (3), y descarta si H<0. Comprueba 1−y−(1−t)k>0 con los peores extremos. El lado derecho de (3) se acota por arriba por E usando el extremo superior de t en el numerador, el inferior en el denominador y los superiores de y,k. Para y se usa que x/(x−u) decrece en x>u≥0.

Sea D₀ el máximo de t(1−t) en la subcaja y sean b,q las tangentes afines en el centro de las variables y,k a

    z²/(32D₀),    z²/(32D₀R₀),

respectivamente. Se cumple C₀R₀≥b, C₀≥q. La segunda función es convexa por ser z²/R₀ el supremo en l real de 2lz−l²(1−y²). Para cualquier B>0,

    C₀(R₀+h²)−A ≥ b−M(B,y,k)−max(0,B−q)H.

El último miembro es cóncavo en cada una de y,k por separado. La subcaja se valida si existe un mismo B para el que sus cuatro esquinas dan más de E. Los valores racionales ensayados para B solo afectan a la velocidad de la prueba. Esta verificación, con bisecciones cerradas, procesa 52423 cajas contando las subdivididas.

### 4.4. Promedio y elección de v,α

Poner F=L₁†A₁†A₁L₁, G=L₀†L₀ en el prefijo. Normalizar temporalmente ambas a traza dos y usar las mismas letras. El objetivo en estas unidades es

    Tr(F U G U)+Tr(F J G J)≤2.                                       (4)

La cota (3.1) ya da el presupuesto buscado si √(det F det G)≤(1+y)/2 en estas unidades. En el resto, N=(F+G)/2 satisface det N>(1+y)/2 por concavidad de la raíz del determinante. Como U,J son positivas semidefinidas, sustituir F,G por N,N aumenta o conserva el lado izquierdo de (4). En efecto, la diferencia para U es ‖U^(1/2)(F−G)U^(1/2)‖_F²/4, e igual para J.

Elegir las fases para que N tenga diagonal 1−d,1+d y entrada cruzada c≥0. Entonces d²+c²<(1−y)/2. Poner w=√(1+d), p=23/20 y a=1/10. El coste para N,N es

    [v(1−d)−2α c+α² w²/v]² + w⁴/v² + 2y[c−α w²/v]².                  (5)

Si 2yc²≤d²(1−d), usar v=w, α=0. El coste es 2−d²(1−d)+2yc². Esta v es admisible en §4.2. En efecto, con e=√((1−y)/2) se tiene w≤√(1+e), y la cota requerida se reduce a 4e√(1−e)≤1+e, cierta al multiplicar 2√(e(1−e))≤1 y 2√e≤1+e.

En otro caso usar v=min(w,p), α=min(a,c v/w²). Cuando w≤p, c≤aw, esto anula el término cruzado de (5) y reduce el primer cuadrado respecto a α=0, con lo que basta. Para las restantes posibilidades se emplea promedio de certifica_rango_tres.py. Su caja inicial es 1/2≤w≤4/3, 0≤c≤3/4, separada en w=p. En las subcajas [v₀,V]×[c₀,C] se acota d entre d₀=v₀²−1 y D=V²−1, y |d|≥b=max(0,d₀,−D). Así y≤Y=1−2(b²+c₀²). Se descartan Y≤0 y 2YC²≤b²(1−D).

Para V≤p se puede suponer c>aw, por el caso anterior. Con α=a, los dos corchetes de (5) son no negativos y se acotan por V(1−d₀+a²)−2ac₀ y max(0,C−av₀). El término central es a lo sumo V². Para v₀≥p se exige primero c₀p≥aV² para usar α=a. Los dos corchetes se acotan por p(1−d₀)+a²V²/p−2ac₀ y C−av₀²/p, y el término central por (V²/p)². El primer corchete siempre es no negativo por la positividad de N. La cobertura comprueba (5)≤2 en 11936 cajas contando las subdivididas.

Todo se ha elegido antes de observar C. El coste (4) es precisamente 𝒱, de modo que (2.1) da el cuarto.

## 5. El eje (ξ,0) para 0<ξ<1 y √(1−ξ²)≥1/25

La prueba usa dos testigos duales. Su verificación finita se realiza con el programa certifica_eje.cpp. En esta sección la letra ξ denota el primer singular físico y x se emplea para una variable reescalada.

### 5.1. Coste y reducción a tres variables reales

Escribir ξ para el primer singular de la correlación blanqueada, s=√(1−ξ²). Se usa el coste

    C=‖PP†−ξ v XE₁T†‖² + s²v² ‖XE₁T†‖² + v⁻² ‖XE₂T†‖²

y se prueba C D_hoja≥16β²|det P|², donde D_hoja es la traza D de §2.1. Los pares permitidos son

    m=0     v=1,        β=1+15ξ²/(1000+600ξ²),
    m=±1    v=V^m,      β=1,    V=1+10ξ/(29+13ξ²).

Sea W=diag(1/v,v) RQ†, con Q=T⁻¹P, R=X⁻¹P. Poner

    x=ξ/s,   Y=1/s=√(1+x²),   a=W₁₁/s,   b=W₂₂,   d=det W/s.
    δ=d−xb,   G=[[2δ,a−x,b],[a−x,0,1],[b,1,0]],   N=‖G‖_*/2.

Por la Gram bilineal de la adjunta clásica, C≥2s |det(XT†)| N. En efecto, la Gram de las tres matrices del coste, permutando las dos últimas, es s det(XT†) G. Aquí PP†=X diag(v,1/v) W T†. Por la norma nuclear de diag(Y,1)RQ†diag(Y,1), usando la media aritmética y geométrica en las dos entradas fuera de diagonal,

    D_hoja/2 ≥ q = √(v²Y²|a|²+|b|²/v²+2Y(|d|+|ab−d|))+vx Re a.

Como |det P|²=s|det(XT†)| |d|, basta probar N q≥4β² |d|.

Cambiar b,d por una fase común conserva ambos factores. En G esto actúa por congruencia con diag(ω,conj ω,ω), donde ω² es la fase. Tomar d=−D con D>0. Ahora sustituir a,b por sus partes reales no aumenta N, por convexidad y conjugación. Tampoco aumenta q, pues |Re a Re b+D|≤|ab+D|+|Im a Im b| y v²Y²(Im a)²+(Im b)²/v²≥2Y|Im a Im b|. Para a,b reales queda

    q=vxa+max(√((vYa+b/v)²+4YD), |vYa−b/v|).                          (1)

Así se incluyen ambas posibilidades para el signo de ab+D. La expresión es estrictamente positiva porque el máximo domina vY|a| y D>0.

### 5.2. El certificado dual en variables continuas

Para −1<h<1 escribir γ=(1−h)², ρ=(1+h)². La meta N q≥4β²D equivale, optimizando γ/ρ, a

    γ N + ρ q ≥ 4β(1−h²)√D    para todo h.                             (2)

Se buscarán A,B,z,M reales con z,M≥0 y

    N≥zD−Aa−Bb+M.                                                       (3)

El segundo testigo se obtiene directamente de (1). Para σ=±1 definir

    fσ=ρ(Y+σx)−σγ A/v,   lσ=ρ+σγ vB,    Qσ=fσ lσ.

Si los cuatro factores son no negativos, entonces

    ρ q≥γ(Aa+Bb)+2√(min(Q₊,Q₋) D).                                     (4)

En efecto, tomar l=(γA/(ρv)−x)/Y, r=γvB/ρ. Los signos exigen |l|,|r|≤1. Escribir p=vYa, w=b/v, τ=1−|l−r|/2. Multiplicar el primer argumento del máximo de (1) por τ y el segundo por 1−τ, usando Cauchy en el primero. Se obtiene la cota inferior

    [(l+r)/2](p+w)+[(l−r)/2](p−w)+2√(YD) √(τ²−(l+r)²/4).

El radicando final es 1−|l−r|−lr=min((1−l)(1+r),(1+l)(1−r)). Al restaurar el término vxa y multiplicar por ρ queda (4).

Por (3), (4) y la media aritmética y geométrica, es suficiente

    γ√(z M)+√Qσ ≥ 2β(1−h²)    para σ=±1.                                (5)

Para obtener (3) basta N≥λ_max(G)−δ por la desigualdad triangular en los autovalores de G. Supóngase 0<z<1, y defínanse P₀=−A, H₀=−xz−B. Si P₀²+H₀²≤1−z², se puede tomar

    M=(1+z)/2 − (P₀−H₀)²/[2(1−z)] − xP₀.

En efecto, sea c=√((1−z)/2). Evaluar G en el vector (c,P₀/(2c),H₀/(2c)) y completar el peso que falta para norma al cuadrado uno mediante el vector unitario (0,1,1)/√2. El promedio no excede λ_max(G) y al restarle δ resulta (3). En la frontera P₀²+H₀²=1−z² el término independiente se simplifica a M=A(x+B)/(1−z). Este será el caso usado para el testigo numérico, eligiendo

    z=(√(1−A²−(B/Y)²)−(x/Y)B)/Y.

Hay dos testigos analíticos auxiliares. Para z=1/(2Y), A=B=0 se tiene M=3/[8(1−z)]≥3/8 y basta

    γ√(3/(16Y))+ρ/√(Y+x) ≥ (203/100)(1−h²).

Para z=M=1, A=0, B=−x se usa directamente λ_max(G)≥1. Si ρ≥γ[5(Y+x)+(5/4)x], ambos Qσ son al menos 5ργ porque v≤5/4, de modo que (5) se cumple. La primera condición cubre h≤−493/512 y la segunda h≥493/512, ya que Y≤25, x≤25, 2β≤203/100 y al dividir entre γ resulta (1+h)/(1−h)≤19/1005 o ≥1005/19 respectivamente.

### 5.3. Cobertura racional de (5)

Se escribe t=x/(1+Y), de modo que x=2t/(1−t²), Y=(1+t²)/(1−t²), ξ=2t/(1+t²). Se tiene t≤√(24/26)<493/512. Se cubre la caja 0≤t≤493/512, |h|≤493/512 con tres cartas en coordenadas u,w. Siempre 0≤u≤493/512 y t=u t₀, h=u h₀. En la carta central t₀=1, h₀=w∈[−1,1]. En las otras dos t₀=w∈[0,1] y h₀=±1.

En cada subcaja el verificador quick intenta primero las dos pruebas analíticas anteriores. El verificador certify usa en cambio dos constantes U,j para esa subcaja y toma

    C₀=U−2+t j,    A=t U,    B=t C₀.

La función test comprueba que el radicando de z, el propio z, zM y los cuatro factores de Q son positivos. Devuelve para los dos signos la diferencia izquierda menos derecha de (5) dividida por u². Cuando el extremo inferior de t supera 0.12 lo hace por cálculo directo. Para las otras cajas se usan las identidades siguientes, que evitan dividir por números próximos a cero.

    X=2/(1−t²),   V₀=X+C₀,   R₀=U²+V₀²,   e=√(1−A²−(B/Y)²),
    p=X V₀+(2X V₀−V₀²−Y²U²)/(1+Y e),
    Z₀=(zM−1)/t²=[U V₀(p−R₀)−(j+t X)²]/R₀.

Basta racionalizar 1−z=t² R₀/(2+t²p), donde 2+t²p=Y²+xB+Y e, y usar V₀−U=t(j+tX). Para t>0 se tiene z<1 porque la identidad P₀²+H₀²=1−z² solo permitiría z=1 si A=x+B=0, lo cual daría R₀=0 y se excluye en la división. Para el otro término poner

    F=U/v,   G₀=v C₀,   v₁=(v−1)/t,   J=j+v₁(C₀+U/v),    bσ=2/(1−σt).
    qσ=(Qσ−ρ²)/u²
       =t₀ σ ρ [8h₀+t₀(ρ σ bσ+γ(J+σ bσ G₀))]−γ²t₀² F G₀.

En efecto G₀−F=−2+tJ, Y+σx=1+σt bσ y ρ−γ=4h. Con β₀=(β−1)/t², calculado sin dividir por t, la diferencia normalizada de (5) es

    4h₀²−2β₀t₀²(1−h²)+γ t₀² Z₀/(1+√(zM))+qσ/(√Qσ+ρ).

Se usan las expresiones extendidas en t=0. El caso físico ξ=0 se cubre por §3.1. El cambio de fórmula a 0.12 solo afecta a la eficiencia de la aritmética de intervalos, pues las dos expresiones coinciden para t>0.

La rutina certify acepta una subcaja si el intervalo calculado tiene extremo inferior positivo para ambos signos. También puede verificarlo usando el valor en el centro y los intervalos de las derivadas parciales de test sobre la subcaja, por el teorema del valor medio. Para esto D es un tipo con intervalos de valor y dos derivadas, y los operadores implementan las reglas de derivación. La búsqueda flotante Search únicamente propone las constantes U,j. Cada una se convierte en un intervalo diádico que la contiene.

## 6. Extremo del eje (x,0) para 0<√(1−x²)≤1/25

En este intervalo se puede dar una demostración analítica. Se retoma la letra x para el primer singular físico y se pone s=√(1−x²).

Sean E₁,E₂ los proyectores coordenados. Tomar V=diag(v,1/v), 4/5≤v≤5/4. El coste es

    C=‖PP†−x XVE₁T†‖² + s²‖XVE₁T†‖² + ‖XVE₂T†‖².

Se probará CD≥16κ|det P|² para κ=1 en todo el intervalo de v y también para κ=1.019 si v=1.

Sea M=V⁻¹ R Q† con M₁₁=b, M₂₂=a, det M=d. Probar el producto se reduce a

    N q ≥ 4κ v |d|,                                                         (1)
    N² = |d−x a|²+s²|a|²+|b−x|²+s²,
    q = √(|a|²+v⁴|b|²/s⁴+2v²(|d|+|ab−d|)/s²) + xv² Re(b)/s².

En efecto, se tiene D≥2q/v tomando la norma nuclear de S⁻¹ RQ† S⁻¹, S=diag(s,1), y acotando por abajo la suma de los cuadrados de los módulos de las dos entradas no diagonales mediante dos veces el módulo de su producto. Por otra parte C≥2 |det(XVT†)| N. Para ver esto último, el coste es el promedio de

    ‖PP†−(x−ωs) XVE₁T†‖² + ‖XVE₂T†‖²

para dos valores opuestos de ω de módulo uno. Por la Gram bilineal de la adjunta cada una de estas sumas domina

    2|det(XVT†)| √(|d−x a+ωs a|²+|b−x+ωs|²).

Elegir la fase de ω para anular el término lineal en ω y su conjugado dentro de la raíz, lo que deja N en ambas raíces. Finalmente |det(XVT†)| |d|=|det P|².

En (1) se puede hacer d real por una fase común de a,d. Con d real, basta demostrar la desigualdad para a,b reales. En efecto, N no aumenta al tomar partes reales y q tampoco por convexidad real a d fijo y simetría bajo conjugación (véase §5.1 para la estimación directa del radicando).

### 6.1. Prueba escalar del extremo

Por continuidad se puede tomar b=σ t, con t>0 y σ=±1, y por un cambio simultáneo de signos en a,d tomar d=σ t p, p>0. Escribir h=σ x, B=v²t/s², m=√(1+t²−2ht). Se tiene

    N²=m²+(a−htp)²+s²t²p²,
    q=a+v²t/(1−h)                 si a≥p,
    q=√((a−B)²+4Bp)+hB             si a≤p.

Si h=x, en ambos casos se cumple q≥2√(Bp) y q≥xB. Además N²≥2stp m. Si t≤1/2, m≥1/2≥2κ²s, lo que basta para (1). Para t>1/2 usar N≥stp y q≥xB. Basta xvt≥4κs, cierto por las cotas en x,v,t.

Queda h=−x. Probemos primero que para cualquier w>0

    m√(1+w²) [v²t/(1+x)+w] ≥ 4κvtw.                                     (2)

Con l=log t, u=log w, la razón del lado izquierdo a 4vtw es

    √((cosh l+x)/(1+x)) √(cosh u) cosh((l−u+log(v²/(1+x)))/2).

Cada factor es al menos uno. Si v=1 se obtiene más. Los dos primeros factores dominan cosh(l/2) y cosh(u/2), respectivamente. Al usar cosh r≥1+r²/2 y Cauchy–Schwarz la razón es al menos

    1+[l²+u²+(l−u−log(1+x))²]/8 ≥ 1+log²(1+x)/24 > 1.019.

En efecto log(1+x)≥log(1.99)>0.68, como se ve con los dos primeros términos positivos de la serie de 2 arctanh(99/299). Esto prueba (2).

Si a≥p, se tiene N≥m√(1+p²), por lo que basta (2) con w=p. Supóngase a≤p. Si p≥B, entonces q≥2√(Bp)−B≥√(Bp). Como N²≥2stp y 8κ²s≤1, se obtiene (1). Para p<B se tiene q≥p porque a≤p. Entonces N≥stp resuelve el caso sp≥4κv. Podemos suponer p<B y sp<4κv.

Poner ρ=p/B, γ=(1−ρ)/(1+ρ). La tangente de la raíz en a=p da

    q≥v²t/(1+x)+p+γ(p−a).

Sean u=(a+xtp)/(1+xt), w=min(p,|u|). De m²=(1+xt)²+s²t² resulta N≥m√(1+w²). Además

    q≥v²t/(1+x)+w+[1+γ(1+xt)](p−w),

puesto que p−a=(1+xt)(p−u) y u≤p. Por (2), los dos primeros sumandos multiplicados por N aportan al menos 4κvtw, también si w=0. Para el último sumando basta, dado que N≥1+xt,

    (1+xt)[1+γ(1+xt)]≥4κvt.

Con j=vt, k=x/v, al multiplicar por 1+ρ esta afirmación equivale a

    (1+kj)(2+kj)−4κj ≥ ρ j(4κ+k+k²j).

Se tiene ρj=ps²/v<4κs≤0.16κ. Si κ=1, usar 0.798≤k≤1.25 y que 3k−0.16k² es creciente en ese intervalo. La diferencia entre ambos miembros domina

    0.798² j²+(3·0.798−4−0.16·0.798²)j+2−0.16·5.25.

Si κ=1.019 se tiene v=1, 0.99≤k≤1 y ρj<0.164. La diferencia domina

    0.99² j²+(2.97−4.076−0.164)j+2−0.164·5.076.

Los dos polinomios tienen coeficiente principal positivo y discriminante estrictamente negativo, con todos los decimales escritos como racionales exactos. Esto completa (1) y extiende a todo el eje abierto 0<x<1 las tres parejas de §5.1. Para v=1 se usa que (1+15/1600)²<1.019.

### 6.2. Elección antes de C y una franja de singulares no nulos

Probamos el cuarto para 0<x<1 y 0≤y≤x²/100 con todas las diagonales. Normalizar F,G de §2.1 a traza dos. Si θ²√(det F det G)≤1 basta (3.2). En caso contrario N₀=(F+G)/2 cumple det N₀>1/θ². Si su diagonal es 1−d,1+d, se sigue

    |d|≤x                             para x≤1/3,
    |d|≤√((27x−5)/(27(1+x)))         para x≥1/3.

Dominar E por el presupuesto con singulares x,0 y ambas diagonales Λ=diag(1,1+y). La diferencia en la segunda coordenada es y por la matriz con filas (1,−1) y (−1,1). Usar las parejas de §5.1 con ξ=x, cuyas desigualdades de hoja se acaban de probar para todo 0<x<1. Tras la transformación de F,G por Λ^(1/2), sin otra normalización, el segundo término de coste promediado es

    𝒱=v²F₁₁G₁₁+v⁻²(1+y)² F₂₂G₂₂ ≤ v²(1−d)²+v⁻²(1+x²/100)²(1+d)².

Por (2.1), con κ=β² basta probar que el último miembro es a lo sumo 2β⁴. Escribir j=|d|/x, j₀=11/(50+25x²) y e=(200+x²)/10000. Si j≤j₀ tomar v=1. Por (1+u)⁴≥1+4u basta

    2j₀²+e(1+xj₀)²≤120/(1000+600x²).

Si j≥j₀ tomar m=sign d, k=10/(29+13x²), V=1+xk, n=2k+xk². Al multiplicar por V²/x² la diferencia entre el coste y dos, se requiere

    n²−2n(1+V²)j+(1+V⁴)j² + e f(j) ≤ 0,

donde f(j)=(1+xj)² para d>0 y f(j)=V⁴(1−xj)² para d<0. Por convexidad en j basta evaluar ambos extremos del intervalo admisible, j₀ y el superior 1 o √((27x−5)/(27x²(1+x))) según corresponda. La función avg de certifica_eje.cpp comprueba estas desigualdades unidimensionales en todo el intervalo x∈[0,1]. Esto demuestra el cuarto, incluida la franja indicada.

## 7. Singulares arbitrarios

Resta probar L=9/8 en el enunciado para 0<y<x<1. Se aplica §3.3 con θ=9/8, que en este apartado se denota por T. Ambas familias de costes tendrán 𝒱≤2. Las matrices F,G están normalizadas a traza dos y sus versiones transformadas por Λᵢ no se vuelven a normalizar.

### 7.1. Tres opciones

Sea d tal que (F+G)/2 tenga diagonal 1−d,1+d. En el caso que permite éxito se tiene −1<d<1. Valen

    F₁₁ G₁₁≤(1−d)²,    F₂₂ G₂₂≤(1+d)²,    √(det F det G)≤1−d².

Primero, si T²(1+y)≥(1+x)(1−d²), la cota (3.1) basta. En particular es suficiente T²(1+y)≥2(1−d²). Segundo, si 2(T−1)≥y(1+d), dominar E por el presupuesto de singulares x,0 y diagonales diag(1,1+y). Se usa el cuarto del eje completo probado en §§5 y 6. La pérdida es la raíz del producto de los dos factores de traza, a lo sumo su media 1+y(1+d)/2≤T.

En los demás casos tomar 0<y<1 y dos auxiliares. Para el primero, Z₁=diag(x,0), escoger

    Λ₁=diag(l/(1−d), m/(1+d)),          l²+m²≤2,  l,m>0.

Aplicar el coste del eje con v=1. La desigualdad de hoja para ese v se prueba en §5 cuando √(1−x²)≥1/25, y en §6 para el intervalo restante. El segundo término promediado es F₁,₁₁ G₁,₁₁+F₁,₂₂ G₁,₂₂≤l²+m².

Para el segundo auxiliar, Z₂=zI, elegir

    Λ₂=diag(r,1/((1−d²)r)),            0<z<1, r>0.

El coste de §3.1 ajustado a F₂,G₂ tiene segundo término promediado 2√(det F₂ det G₂)≤2.

Tomar pesos p,1−p. En la coordenada 1 del blanqueamiento, para las dos combinaciones simétrica y antisimétrica, las razones entre la inversa media y la inversa real son a lo sumo

    p(1−d)/l + 2(1−p)/((1+z)r).

Se elige z de modo que T²(1+y)≥(1+z)(1−d²). Como se descartó la primera opción, resulta x>z. Así (1−x)/(1−z)≤1 y (1+x)/(1+z)≤2/(1+z). En la coordenada 2 las razones son

    (1±y)[p(1+d)/m + (1−p)(1−d²)r/(1±z)].

Poner

    W=z(1−y²),   A=T m(z−y),    L=T y(1−z²),    J=(1+d)W−A.
    p=A/((1+d)W),      (1−p)(1−d²)r=L/W.

Las razones de la segunda coordenada quedan en T. Si J=0 se omite el segundo auxiliar, con lo que las razones solo disminuyen. Para la primera, multiplicando por l(1+d)W L(1+z), basta

    A≥0,   J≥0,    T²(1+y)−(1+z)(1−d²)≥0,
    P=T l(1+z)(1+d)W L−(1−d)[A L(1+z)+2l J²] ≥0.                     (2)

### 7.2. Cobertura exacta

El programa certifica_mezcla.py usa (l,m)=(1,1),(9/10,109/100) y valores racionales de z. En la caja y∈[0,1], d∈[−1,1], verifica que se cumple al menos una de las tres opciones. Usa coordenadas y,(1+d)/2 y convierte todos los polinomios a la base de Bernstein de grados 4,3. El coeficiente de índice k,h de un monomio de grados i,j es

    binom(k,i) binom(h,j) / [binom(4,i) binom(3,j)].

Se limpian denominadores por un factor positivo común en cada polinomio. Los coeficientes no negativos certifican la no negatividad por ser una combinación convexa. Si un polinomio de un grupo tiene todos sus coeficientes estrictamente negativos, se puede descartar el grupo en la subcaja. En las subdivisiones por mitades, split usa la regla de De Casteljau escalando todos los coeficientes por 2 elevado al grado en el eje subdividido. El proceso solo acepta una subcaja cuando un mismo grupo satisface todas sus desigualdades sobre ella. La ejecución final procesa 85 cajas contando las subdivididas.

En el tercer caso esto prueba la comparación de inversas con θ=T. La mezcla de §3.3 y la fórmula (2.1) concluyen la prueba del teorema.

## 8. Reproducción

Los tres programas siguientes bastan para verificar las partes asistidas por ordenador. Los dos programas Python requieren Python 3.9 o posterior y usan exclusivamente la biblioteca estándar. No se debe desactivar la evaluación de las aserciones. Las primeras dos órdenes ejecutan las pruebas de §4 y §7, respectivamente.

    python certifica_rango_tres.py
    python certifica_mezcla.py

En la ejecución de referencia aparecen los recuentos 52423 y 11936, y luego 85.

Para §§5 y 6 se necesita un compilador con enteros de 128 bits. Por ejemplo, con Zig en Windows se puede usar

    zig c++ -std=c++17 -O3 -ffp-contract=off -nostdlib++ -fno-exceptions certifica_eje.cpp -o eje0.exe
    .\eje0.exe

El programa representa un intervalo por enteros con denominador 2³⁹. El producto y la división se redondean hacia fuera con un paso adicional después de truncar. Las raíces enteras se corrigen por comparación exacta de cuadrados. Los extremos se limitan a 2⁶¹ en valor absoluto antes de cada operación, de modo que sumas, productos y cocientes intermedios caben en los tipos indicados. Un fallo en estas cotas o en el dominio de una operación rechaza la prueba de la subcaja. Las subdivisiones usan mitades y extremos diádicos. Un corte por profundidad o número de cajas produce salida con error.

En la ejecución de referencia avg visitó 683 intervalos. Los recuentos de rec, incluyendo cajas subdivididas, fueron

    m       zona −1       zona 0       zona 1
   −1         4879         27483          573
    0         4111         57433          657
    1         3935         95265          901

Los recuentos pueden variar con el optimizador que propone los testigos. El éxito del verificador exige completar las nueve coberturas y la del promedio.




## 9. Una cota independiente cuando el cruce de A se anula

Usamos las convenciones y la reducción de §§1 y 2 de este anexo. En las condiciones de ese enunciado, también se puede tomar L=1 si en el prefijo se tiene A₀†A₁=0 y x≤3/5, para todas las diagonales y todo 0≤y≤x. Manteniendo A₀†A₁=0, se puede sustituir la cota sobre x por la condición siguiente para cada resultado de C con alguna posibilidad de éxito positivo,

    r=‖T Z‖_F / ‖T‖_F ≤ 3/5,

lo cual se cumple en particular si x≤3/5. Aquí T y P se toman tras la compresión de C. Si x=1, la prueba usa directamente la pseudoinversa y la condición de soporte de §2.1.

### 9.1. Prueba

Para un resultado de C con posibilidad de éxito, escribir H=PP† (solo en esta nota). Sean h y hu² sus autovalores, con h>0, u≥1. Poner

    g=4 det H / (Tr √H)²=4hu²/(1+u)²,        R=√(Tr H²/2)≥h(1+u²)/2.
    c=min(g,h/(√2 r))  si r>0,                 c=g  si r=0.

El coste para la hoja es

    C=‖H‖_F² + ‖X‖_F² ‖T‖_F²/2 − 2c Re Tr(X Z T†).

Primero, C D ≥16|det P|². Para comprobarlo, escribir s=‖X‖_F ‖T‖_F y k=Re Tr(X Z T†), de modo que |k|≤rs por Cauchy–Schwarz de Frobenius.

Sea U la unitaria en P=√H U y tomar p>0 con p²‖X‖_F²=p⁻²‖T‖_F²=s. Aplicar Cauchy–Schwarz de Frobenius a la pila Y=[Q;−R_hoja] de §2.1, R_hoja=X⁻¹P, usando E⁺ y su soporte, con la matriz fila W=[p⁻¹T,−pX]. Se tiene WY=(p+p⁻¹)P, de donde

    4(Tr √H)² ≤ |Tr(WY U†)|² ≤ Tr(W E W†) D = 2(s−k)D.

Basta por tanto C≥2g(s−k). La media aritmética y geométrica da C≥2Rs−2ck. En consecuencia basta

    R−g ≥ (g−c) r.

Cuando c=g esto es cierto por R≥h(1+u²)/2≥g. En el resto, para r≤3/5 se usa

    (R+h/√2)/g ≥ (u²+1+√2)(1+u)²/(8u²)
                 ≥ (1+(1+√2)^(1/3))³/8 > 8/5.

La segunda desigualdad se verifica derivando respecto de u, con mínimo en u³=1+√2. Para la última basta 1.34³<1+√2 y 2.34³>12.8.

Ahora extender aC a todos los resultados de A mediante

    ‖M P†‖_F² + ‖X_bruto‖_F² ‖T‖_F²/2 − 2c Re Tr[(M P⁻¹)† X_bruto Z T†].

En efecto, en una hoja contribuyente M=√a P y X_bruto=√a X, y las rotaciones de salida no afectan a la expresión. Para cualquier resultado, incluso rectangular, se tiene

    ‖M P⁻¹‖_F=‖M P† H⁻¹‖_F≤‖M P†‖_F/h,
    ‖X_bruto Z T†‖_F≤r ‖T‖_F ‖X_bruto‖_F.

Por c r≤h/√2, el coste extendido es no negativo. El término cruzado se anula al sumar sobre A porque ∑M† X_bruto=K†conj(B₀) A₀†A₁ L₁=0 en el prefijo. Para los resultados de C sin posibilidad de éxito se usa directamente la expresión sin término cruzado. Al sumar sobre C como en §2.2, el segundo término tiene presupuesto (Tr F)(Tr G)/2, que en la normalización de traza dos vale dos. La optimización en t de (2.1) da el cuarto.


### 9.2. Una variante sin hipótesis sobre el cruce de A

Para x≤1/√2 basta que en cada hoja contribuyente se cumpla

    Re Tr[(H−mI)X Z T†]≤0,        H=P P†,   m=Tr H/2.

Esto incluye el caso en que todos los P contribuyentes son proporcionales a unitarias. También incluye el caso en que la parte hermítica de X Z T† tiene menor valor esperado en la dirección propia de H de mayor autovalor que en la otra dirección.

En efecto, se toma ahora

    C=‖H‖_F² + ‖X‖_F² ‖T‖_F²/2 − 2 Re Tr(H X Z T†).

Con las letras de la prueba anterior, se cumple C≥2Rs−2mk≥2g(s−k), pues R≥m≥g y k≤s. Por la misma aplicación de Cauchy–Schwarz resulta CD≥16|det P|². El coste extendido lleva ‖M P†‖_F² como primer término, ‖X_bruto‖_F² ‖T‖_F²/2 como segundo y −2 Re Tr[(M P†)† X_bruto Z T†] como cruce. Es no negativo en todos los resultados, pues ‖X_bruto Z T†‖_F≤x ‖X_bruto‖_F ‖T‖_F. Se pueden conservar también los resultados de C sin éxito y ahora el cruce se anula por completitud en C, como en §2.2. El presupuesto del segundo término es el mismo.

## 10. Extensión a un conjunto abierto del prefijo

En la primera proposición del §9 se puede sustituir A₀†A₁=0 por una desigualdad no estricta. Se conserva la condición x≤3/5, o la variante local r≤3/5. Usar las matrices del prefijo de §2.1 de este anexo, sin normalizar F,G de nuevo y con H referido al prefijo. Poner

    b = Tr(H K₀ K₀† G_B K₀ K₀†),      b₀ = (Tr H)(Tr G_B)/2,      f = (Tr F)(Tr G)/2,
    J = K₀† conj(B₀) A₀† A₁ L₁,       e = ‖J‖_F √(Tr(K₀† G_B K₀) Tr G).

Una condición suficiente para L=1 es

    e ≤ 2 √f (√b₀−√b).

En particular, si b<b₀ se admite un cruce de A pequeño y no nulo. En efecto, el coste extendido del §9 sigue siendo no negativo. Al sumar sobre A, el cruce tiene valor absoluto a lo sumo

    2 t c ‖P⁻¹‖_op ‖J‖_F ‖T Z‖_F
       ≤ √2 t σ_min(P) ‖J‖_F ‖T‖_F
       ≤ t ‖P‖_F ‖J‖_F ‖T‖_F.

Se usó c r≤σ_min(P)²/√2. En los resultados de C sin éxito se omite el cruce. Al sumar sobre C, Cauchy–Schwarz acota la suma de los valores absolutos por t² e. La fórmula antes de (2.1) permite conservar el valor exacto de su primer término en lugar de acotarlo por b₀ t². Resulta

    16 E(h | prefijo) ≤ b t² + f/t² + e.

Minimizar en t da el resultado porque 2√(b₀ f)=4ℬ.


## 11. Una barrera para mezclar inversas de dos familias

Se usan las coordenadas y normalizaciones de §§2 y 3 de este anexo, con B congelado y orden C,A,D. El resultado concierne solo al método de comparación de inversas de §3.3. No da una probabilidad alcanzable ni refuta el cuarto. De hecho se obtiene una obstrucción ya con F=G=I y singulares estrictamente interiores. Estos datos son admisibles tomando diagonales identidad en A y D, y un B de dos filas con ambos bloques identidad.

### 11.1. Modelo y coste de la comparación

Escribir E(x,y) para la matriz de bloques con diagonales I y cruce diag(x,y), con 0≤y≤x<1. Se admiten todos los auxiliares

    Eᵢ = diag(Aᵢ,Bᵢ) E(zᵢ,wᵢ) diag(Aᵢ,Bᵢ)†,
    0≤zᵢ<1,     wᵢ=zᵢ o wᵢ=0,     dᵢ=|det Aᵢ det Bᵢ|,

con Aᵢ,Bᵢ matrices complejas invertibles de orden dos. Estos símbolos locales indican cambios de base independientes. Incluyen signos, fases y permutaciones. En particular no se exige que las diagonales de los auxiliares conserven la base de E.

Cada coste auxiliar se usa con su garantía de hoja CᵢDᵢ≥16κᵢ|det P|². Aquí Dᵢ es la traza de la pila de §2.1 contra Eᵢ⁻¹ y κᵢ>0. Si los coeficientes de los dos términos del presupuesto de §2.2 son aᵢ,bᵢ en unidades de (2.1), la condición para la barrera es

    √(aᵢ bᵢ) ≥ √dᵢ.                                                     (1)

En efecto, en §3.1 y §7.1 sin reescalado se tiene aᵢ=1. En el coste de iguales ajustado según §3.2, Fᵢ=Bᵢ†Bᵢ y Gᵢ=Aᵢ†Aᵢ dan bᵢ=√(det Fᵢ det Gᵢ)=dᵢ. En el del eje de §§5 y 6 se tiene

    2bᵢ=v²(Fᵢ)₁₁(Gᵢ)₁₁+v⁻²(Fᵢ)₂₂(Gᵢ)₂₂ ≥ 2dᵢ

por media aritmética y geométrica y Hadamard. Un reescalado recíproco de ambos términos conserva (1).

Supóngase que se suman costes con pesos pᵢ≥0 y se compara

    Σ qᵢ Eᵢ⁻¹ ≤ θ E(x,y)⁻¹,      qᵢ≥0.

Por Cauchy–Schwarz, con N=Σ √(pᵢκᵢqᵢ)>0,

    Σ pᵢ Cᵢ ≥ 16|det P|² Σ pᵢ κᵢ/Dᵢ ≥ 16|det P|² N²/(θD).

Tras optimizar la escala común de §2.2 el factor que certifica esta vía es

    L = θ √[(Σpᵢ aᵢ)(Σpᵢ bᵢ)] / N².

Para p=q de suma uno y κᵢ=1 es exactamente el paso de §3.3. Ahora bien, si un test positivo Ω cumple para cada auxiliar

    Tr(Ω Eᵢ⁻¹) ≥ (t/√dᵢ) Tr(Ω E⁻¹),      Tr(Ω E⁻¹)>0,                 (2)

entonces θ≥t Σ qᵢ/√dᵢ. Además

    N² ≤ (Σ qᵢ/√dᵢ)(Σ pᵢ κᵢ √dᵢ),
    √[(Σpᵢ aᵢ)(Σpᵢ bᵢ)] ≥ Σ pᵢ √dᵢ.

Se concluye L≥t/(sup κᵢ), incluso admitiendo pesos distintos para la comparación y el coste. Las mismas fórmulas valen para integrales con presupuestos finitos.

### 11.2. Test explícito estrictamente interior

Tomar x=15/16, y=1/2 y

    R=diag(31/16,5/4),     S=diag(31/16,1),     Ω=[[R,S],[S,R]]/2.

Se tiene Ω≥0 por R±S≥0. En las direcciones de suma y diferencia de cada coordenada, los pesos son (31/16,0) y (9/8,1/8), luego Tr(Ω E⁻¹)=2.

Suprimir el índice i. Si uⱼ,vⱼ son las filas j de A⁻¹,B⁻¹ y z₁=z,z₂=w, se tiene

    Tr(Ω Eᵢ⁻¹) = Σⱼ [uⱼ R uⱼ†+vⱼ R vⱼ†−2zⱼ Re(uⱼ S vⱼ†)]/[2(1−zⱼ²)].

Como S≥0, vale una cota inferior reemplazando el numerador por la suma de las dos formas diagonales de R−zⱼS. Para iguales, la media aritmética y geométrica de los autovalores da así

    Tr(Ω Eᵢ⁻¹) ≥ [√det(R−zS)/(1−z²)] (|det A|⁻¹+|det B|⁻¹).

En el eje se usa R−zS≥(1−z)R en la primera fila y R en la segunda. La suma de las normas cuadradas de las dos filas de diag((1+z)^(−1/2),1) A⁻¹ √R es al menos dos veces el módulo del determinante. Aplicado también a B esto da la misma cota con el corchete sustituido por √[det R/(1+z)].

Ambos corchetes son al menos √(det R/2). En iguales basta

    2(1−4z/5)−(1−z)(1+z)² ≥ 0.

Poniendo h=z−2/3, la diferencia es 1/135+h/15+(3+h)h², positiva porque 3+h≥7/3 y el cuadrático resultante tiene discriminante negativo. Finalmente |det A|⁻¹+|det B|⁻¹≥2/√d. Se obtiene (2) con

    t = √(155/128) > 1.1004.

En particular, con las garantías sin mejora κᵢ=1 se pierde al menos este factor en el ejemplo. Incluso conservando las mejoras de §§5 y 6 del eje, se tiene κᵢ≤1.019, pues (1+15/1600)²<1.019. Por tanto L≥√(155/128)/1.019>1.079. La barrera no trata costes con una mejora mayor ni desigualdades que aprovechen simultáneamente la estructura de la pila real y de los costes para evitar la comparación matricial.

### 11.3. Valor óptimo en la relajación por determinante

En esta sección solo se optimiza la comparación de inversas. En la relajación se cobra √(aᵢbᵢ)=√dᵢ aunque el coste real del eje pueda ser más caro, se usa κᵢ=1 y se permite equilibrar cada coste. Por homogeneidad basta dᵢ=1. En efecto al multiplicar Eᵢ por 1/√dᵢ, el nuevo d es uno y la inversa queda multiplicada por √dᵢ. El mejor factor relajado es el ínfimo de θ con una combinación convexa de estas inversas dominada por θE⁻¹. Esto se deduce también de §11.1 normalizando los pesos qᵢ/√dᵢ, y recíprocamente se toman p=q de suma uno y aᵢ=bᵢ=1.

Sea ζ la única raíz positiva de 2ζ³+ζ²=1, y sean

    k₀=(3ζ²+2ζ−1)/2,     v₀=k₀/(1+√(1−k₀²)).

El supremo del mejor factor relajado sobre x,y es √(1+v₀²), aproximadamente 1.12056. Se aproxima con x→1 por debajo e y=v₀, aproximadamente 0.50563.

#### Dualidad

Para E fijo el ínfimo anterior equivale a

    sup_{Ω≥0, Ω≠0} inf_{i con dᵢ=1} Tr(Ω Eᵢ⁻¹)/Tr(Ω E⁻¹).

En efecto se separa θ E⁻¹ del cierre de la envolvente convexa de las inversas más el cono positivo. Un funcional separador inferior debe ser positivo por ese cono. El cierre no cambia el ínfimo pues E⁻¹ es definida positiva y un error de norma arbitrariamente pequeño se absorbe aumentando θ arbitrariamente poco.

Por promediar las conjugaciones por diag(U,U), U=diag(exp(iα),exp(iβ)) y el intercambio de bloques, basta Ω de la forma de §11.2 con R diagonal no negativa y S diagonal real, |S|≤R. El denominador se conserva y el ínfimo del numerador no disminuye por concavidad e invariancia de la familia. Se puede reemplazar S por |S| pues conjugar por signos en un bloque conserva el ínfimo del numerador y el denominador solo disminuye. Si alguna diagonal de R es nula el ínfimo del numerador es cero, por escalado diagonal de determinante uno en ambos bloques.

Escribir R=diag(r,s), S=diag(rj,sk), con j,k∈[0,1]. Definir

    h_j(z)=(1−jz)/(1−z²),     m_j=inf_{0≤z<1} h_j(z)=(1+√(1−j²))/2.

El denominador es r h_j(x)+s h_k(y). Para iguales, el cálculo de §2 da ínfimo 2√(rs) inf_z √[h_j(z)h_k(z)]. La igualdad se aproxima con A=B diagonales positivas de determinante uno, equilibrando ambas formas diagonales. Para el eje se sustituye la desigualdad allí usada por R−zS≥(1−z max(j,k))R. Se obtiene ínfimo 2√(rs) √min(m_j,m_k). De nuevo basta equilibrar las filas con A=B, permutándolas para situar el mayor de j,k en la primera.

Para el supremo conjunto sobre Ω,x,y se pueden intercambiar las dos coordenadas, tomando j≥k y ordenando los singulares al final. El mínimo del denominador a r,s dados es r m_j+s m_k en sentido de ínfimo. La razón se maximiza eligiendo r m_j=s m_k. Por ello el cuadrado del factor uniforme es

    sup_{j≥k} min{1/m_k, inf_z h_j(z)h_k(z)/(m_j m_k)}.                (3)

#### Optimización de dos escalares

Poner j=2u/(1+u²), k=2v/(1+v²), 0≤v≤u≤1. Entonces

    h_j(z)/m_j=1+(z−u)²/(1−z²),     m_j=1/(1+u²),

y análogamente para k. Cada factor decrece hasta su minimizador y crece después, con el caso u=1 entendido por límite. El ínfimo del producto se puede tomar entre v y u y es no decreciente en u a v fijo. En efecto, al aumentar u, en el intervalo anterior crece el primer factor, y en el tramo añadido basta el segundo evaluado en el extremo anterior. Para u=1 y v<1 el ínfimo es asimismo no creciente en v por el argumento simétrico. En v=1 el ínfimo es uno por límite directo.

Basta entonces u=1. El segundo término del mínimo en (3), dividido por el primero 1+v², es

    inf_{0≤z<1} 2(1−kz)/[(1−z)(1+z)²].

Vale uno cuando k=k₀. En efecto, para z>0 el umbral de k para que cada cociente sea al menos uno es (1/z−1+z+z²)/2. Su mínimo se alcanza en ζ, por derivación, y es k₀. En particular 0<k₀<1, pues 0.65<ζ<0.66. Hasta ese cruce domina en el mínimo el término creciente 1+v², y después domina el término no creciente. Esto prueba la fórmula y el punto límite anunciados. La optimización corresponde a la relajación descrita, y no determina el coste exacto de §7 con todas sus restricciones.
