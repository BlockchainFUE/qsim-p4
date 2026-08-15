# Falsificar una firma

*Traducción de [`forging-a-signature.en.md`](forging-a-signature.en.md), que es la
transcripción de `break_ecc --explain`, la demostración sobre curva elíptica de este
repositorio. No es un resumen ni una reescritura: es lo que el programa imprimió el 14 de
agosto de 2026. Las únicas ediciones son el formato markdown y la eliminación de las tres
líneas de progreso `written to ...`, que dicen dónde puso los ficheros `--dir`. Los
bloques de datos también van traducidos, así que no coincidirán carácter a carácter con lo
que imprime el programa; el documento en inglés sí. Para regenerarlo:*

```sh
cmake -S host -B build -G Ninja && cmake --build build
./build/break_ecc --explain --dir /tmp/demo
```

---

Lo que sigue es una firma siendo falsificada. No una firma copiada, ni un sistema mal
configurado: una firma válida sobre un documento que su supuesto autor nunca vio, hecha
deduciendo su clave privada a partir de información que él mismo publicó a propósito.

Se hace sobre una clave lo bastante pequeña como para romperse en dos segundos, y la
última sección trata de la distancia entre esa clave y una de verdad. El objetivo del
ejercicio no es que esto sea posible hoy. Es que aquello en lo que se confía es que un
cálculo sea difícil, y difícil no es lo mismo que imposible, y los cálculos se vuelven más
fáciles.

## 1. Una cartera, y una transacción que firmó

Una cartera son dos números, generados juntos y nunca separados. Uno se guarda —la clave
privada— y el otro se publica: la clave pública. En este tipo de cadena la clave pública
*es* la cuenta. No hay registro, ni nombre de usuario, ni banco detrás; quien conoce la
clave privada es el propietario, por definición y por el único mecanismo que existe.

Ambas se relacionan por una operación que es rápida en un sentido y que se cree
desesperada en el otro. Toma un punto fijo de una curva, súmalo consigo mismo tantas veces
como diga la clave privada, y obtienes la clave pública. Volver atrás —que te den el
resultado y te pregunten cuántas veces— es el problema del que trata toda esta
demostración.

Conviene ser exacto sobre cuál es la afirmación de seguridad. Nadie ha demostrado que
volver atrás sea difícil. Lo que se sabe es que décadas de gente intentándolo no han
encontrado una forma rápida en un ordenador ordinario. Ese es todo el fundamento, y es
razonable, pero es una afirmación empírica y no una garantía matemática.

```
curva          -x^2 + y^2 = 1 + 8 x^2 y^2  (mod 61)
               la ecuación de Ed25519, sobre un primo de 6 bits
generador      G = (1, 28), de orden 64
clave privada  k = 37
clave pública  P = kG = (51, 41)
```

Estos son los dos ficheros. En un servidor serían exactamente esto, con 32 bytes de clave
donde estos tienen uno:

```
private.pem
  -----BEGIN TOY EC PRIVATE KEY-----
  MAwCAQEEASUDBAAEMyk=
  -----END TOY EC PRIVATE KEY-----

public.pem
  -----BEGIN TOY EC PUBLIC KEY-----
  MAYDBAAEMyk=
  -----END TOY EC PUBLIC KEY-----
```

La codificación es la real: la misma estructura DER y la misma envoltura base64 que
RFC 5915, que es por lo que openssl leerá la estructura de ese fichero. Se negará a
cargarlo como clave, y con razón: ningún toolkit conoce una curva sobre un primo de 6
bits, porque nadie querría una para nada que no sea esto.

Ahora una transacción. Firmar no cifra nada —el texto sigue siendo legible, y eso es
deliberado, porque un libro mayor que todos puedan auditar es justamente el objetivo—. Lo
que la firma añade es un número calculado a partir del mensaje y de la clave privada
conjuntamente, de forma que cualquiera que tenga sólo la clave pública pueda comprobarlo,
y nadie sin la clave privada pueda producirlo.

De ahí se siguen dos propiedades, y son las que tienen peso jurídico. La firma está ligada
a este texto exacto, de modo que cambiar un solo carácter en cualquier sitio la invalida. Y
está ligada a esta clave exacta, de modo que su titular no puede después decir que lo
escribió otro. Esa segunda propiedad tiene nombre —no repudio— y es la que deja de ser
cierta más adelante en este programa.

```
transacción   "pay 10 to alice"
firma         R = (37, 12), s = 21
verifica      sí
```

Ese "sí" es toda la prueba. No hay nada más detrás: ni testigo, ni notario, ni servidor
que recuerde. La afirmación de que esta persona autorizó esta transferencia descansa por
completo en que sólo ella pudo producir ese par de números.

## 2. La clave privada ya no está

```
rm /tmp/demo/private.pem
```

Lo que una cadena publica, y lo que queda aquí:

```
clave pública   (51, 41)
firma           R = (37, 12), s = 21
```

Nótese que esto no es una dirección con hash. Las claves públicas Ed25519 van en las
transacciones en claro, así que toda clave que una cadena haya visto está ya publicada.

Esa frase merece desarrollarse, porque es la parte con consecuencias y es fácil pasar por
encima de ella.

Algunos sistemas publican una huella abreviada de la clave pública en lugar de la clave, y
sólo revelan la clave misma cuando la cuenta se usa por primera vez. Eso da algo de
cobertura. Este tipo de cadena no lo hace: la clave pública está en la transacción en
claro, y un libro mayor es por construcción permanente y replicado. Así que el material
que un atacante necesita está ya en manos de todos, lo está desde el día en que se usó la
cuenta, y no se puede retirar.

Lo que significa que no hay incidente que detectar ni brecha que notificar. No se roba
nada cuando ocurre este ataque. Todo lo que consume se entregó a propósito, por diseño,
años antes.

## 3. Encontrar k a partir de P

La explicación habitual de lo que ocurre a continuación es que un ordenador cuántico prueba
todas las claves posibles a la vez. Esa explicación es falsa, y la diferencia importa,
porque la versión equivocada hace que la amenaza suene a la vez más grande y más difusa de
lo que es.

Probar todas las claves es justo aquello en lo que un ordenador cuántico es *malo*. Contra
una clave bien elegida de este tipo, la fuerza bruta no obtiene ayuda real: la mejor
búsqueda cuántica divide por dos el número de bits de trabajo, así que un esquema pensado
para resistirla simplemente usa una clave más larga y el asunto queda cerrado. Por eso el
cifrado simétrico —el que protege un disco o una conexión— no está en apuros serios.

Lo que se rompe aquí es distinto y mucho más estrecho. La criptografía de clave pública
del tipo que usan las cadenas no se apoya en que una búsqueda sea larga; se apoya en que
una pieza concreta de aritmética no tenga atajo. En 1994 Peter Shor encontró el atajo.
Sólo funciona en una máquina cuántica, y sólo funciona en problemas con una estructura
repetitiva oculta, que es exactamente lo que estas claves tienen y lo que una búsqueda
aleatoria no tiene.

La máquina pone un registro en un estado que lleva todos los candidatos a la vez y
entonces —esta es la parte sin equivalente cotidiano— organiza la aritmética de modo que
los candidatos equivocados se cancelen entre sí, como dos olas que se encuentran
desfasadas dejan el agua plana. Lo que sobrevive no es la respuesta. Es un patrón, y la
respuesta se lee del espaciado de ese patrón con aritmética corriente, después.

Así que la ejecución de abajo mide un par de números. No son la clave. Guardan una
relación fija con ella, y una sola división la recupera.

```
18 qubits: 12 de conteo en dos registros, 6 sosteniendo un punto.
262144 amplitudes, 2,0 MB.

tirada 1   medido (14,  6) en 0,02 s   x no tiene inverso mod 64, reintentar
```

Toda medida lleva la clave, pero sólo alrededor de la mitad permiten extraerla: la división
necesaria no existe para la otra mitad. No ha ido nada mal; sencillamente la respuesta es
ilegible esta vez, y se le vuelve a preguntar a la máquina. Un atacante tiene tantos
intentos como quiera tomarse.

```
tirada 2   medido (41, 45) en 0,02 s   ->  k = 45 * 25 mod 64 = 37
```

## 4. Una transacción que nunca firmaron

La clave privada ha sido reconstruida sólo a partir de información pública. Aquí está el
fichero otra vez, reconstruido —no recuperado de una copia de seguridad, no extraído de un
dispositivo, sino deducido—:

```
recovered.pem
  -----BEGIN TOY EC PRIVATE KEY-----
  MAwCAQEEASUDBAAEMyk=
  -----END TOY EC PRIVATE KEY-----
```

```
k recuperada   37   (la real era 37)
mensaje nuevo  "pay 1000000 to me"
firma          R = (15, 56), s = 1

verificada contra la clave pública *original* (51, 41): ACEPTADA
```

### Qué significa esa aceptación

Esta es la frase que hay que llevarse, y merece leerse despacio.

La firma falsificada no es una copia de la real, ni la repetición de una transacción
antigua. Es una firma nueva, sobre un documento que el propietario nunca vio, y no es
detectablemente distinta de una auténtica, porque no hay nada que detectar. Es auténtica.
Se hizo con la misma clave, por la misma aritmética, y pasa la misma comprobación por la
misma razón.

Ningún examen forense distingue las dos. No hay falsificación que encontrar, en el sentido
en que un perito buscaría una. La comprobación que debía probar la autoría ahora sólo
prueba que alguien tenía la clave, y lo que se ha derrumbado es el supuesto de que eso
significara el propietario.

De ahí se siguen dos consecuencias que no son técnicas.

La primera es que el no repudio funciona en ambas direcciones en cuanto esto es posible. No
sólo es que un atacante pueda firmar como el propietario; es que un propietario puede
después negar una firma auténtica y tener razón al señalar que cualquiera pudo hacerla. Un
esquema que puede falsificarse no puede condenar ni puede exculpar.

La segunda afecta a asientos ya escritos. Una firma hecha hoy no se vuelve falsa cuando el
esquema se rompa dentro de veinte años, pero sí deja de ser prueba, porque a partir de ese
momento cualquiera pudo haberla hecho. Lo que la preserva no es la firma: es el propio
libro mayor, un asiento fijado en un registro ordenado, replicado y sellado en el tiempo
que miles de partes tenían antes de la ruptura. La cadena sobrevive a la criptografía que
originalmente se usó para autorizar asientos en ella, y eso es un argumento a favor del
sellado de tiempo y de conservar la historia, no a favor del pánico.

## 5. Antes de que nadie entre en pánico

Esa clave era de 6 bits. Ed25519 es de 253. Dos formas de contar lo que eso cuesta, y no
son la misma cuenta:

| tamaño de clave | esta demo (oráculo por tabla) | lo que necesita una máquina real (oráculo por circuito) |
|---|---|---|
| 6 bits | 18 qubits, 2 MB | ~70 qubits, 9 ZB |
| 253 bits (Ed25519) | no existe tal tabla | ~2303 qubits, 10^685 GB |
| 256 bits (secp256k1) | no existe tal tabla | ~2330 qubits, 10^693 GB |

Fíjese en la primera fila. Incluso con *seis bits*, la versión sin la tabla de consulta son
70 qubits, y simular 70 qubits necesita nueve zettabytes: más almacenamiento del que
existe. Y la tabla no escala en absoluto: con 253 bits tendría 2^253 entradas.

La columna de la derecha es 9n + 2*ceil(log2 n) + 10 para una clave de n bits, según las
estimaciones de recursos publicadas. El 9n es la forma del problema: un punto son dos
coordenadas de n bits, y sumar dos puntos en superposición necesita unos nueve registros de
n bits de espacio de trabajo, porque cada multiplicación e inversión modular necesita dónde
poner sus resultados intermedios y nada puede tirarse: un ordenador cuántico no tiene tecla
de borrar, sólo descomputación.

Esta demo se las arregla con 18 porque no construye ese circuito: 6 qubits indexan un punto
en una tabla de 64 entradas, otros 12 hacen el conteo, y sumar un punto se aplica como una
permutación de la tabla. Así que la columna de la izquierda no es una versión pequeña de la
de la derecha. Es una máquina distinta que da la respuesta correcta a este tamaño.

Y estos son qubits *lógicos*, cada uno de los cuales necesita entre mil y diez mil físicos
con las tasas de error actuales. Las máquinas más grandes anunciadas rondan los mil
físicos, sin corregir.

Qué merece la pena hacer al respecto: la exposición es real pero no es la de hoy, y el
arreglo se conoce: el esquema de firma es un recambio, no un rediseño. Lo que no ayuda es
el pánico, y tampoco ayuda pretender que una clave de 6 bits cayéndose en dos segundos
signifique algo sobre una de 253.

### La versión honesta del calendario

Nadie puede dar una fecha, y quien la dé con seguridad está vendiendo algo. Lo que sí puede
decirse es en qué consiste la distancia, que es más útil que un año.

Una máquina que haga esto necesita del orden de dos mil qubits que se mantengan correctos
durante todo un cálculo largo. Los qubits de hoy no lo hacen: conservan su valor una
fracción de segundo y se equivocan con la frecuencia suficiente como para que un cálculo
así de largo fuera ruido mucho antes de terminar. El arreglo para eso se conoce
—corrección de errores, donde muchos qubits físicos poco fiables se combinan en uno lógico
fiable— y a los ritmos actuales cuesta entre mil y diez mil qubits físicos por cada lógico.
Ese es el multiplicador entre las máquinas que existen y la máquina de la última columna de
esa tabla.

Así que la estimación depende de una ingeniería que no se ha hecho, a un coste que es a su
vez una estimación. Las previsiones publicadas por gente seria van de unos diez años a unos
treinta, y el resumen honesto es que el rango es así de ancho porque nadie lo sabe.

### Qué se sigue realmente de esto

Cuatro cosas, en el orden en que importan.

El cifrado y las firmas están expuestos de forma distinta, y confundirlos provoca malas
decisiones. Los datos cifrados pueden copiarse hoy y abrirse cuando llegue la máquina, de
modo que cualquier cosa que deba permanecer confidencial durante décadas ya está en riesgo
ahora, hoy, antes de que exista máquina alguna. Las firmas no funcionan así: una firma no
puede falsificarse antes de que la máquina exista. La exposición ahí son las claves que
sigan en uso cuando llegue.

El recambio ya existe. Los esquemas de firma que se cree que resisten esto se estandarizaron
en 2024, tras una competición pública de ocho años. Esto no es investigación pendiente de
ocurrir; es un componente disponible para montarlo.

La parte difícil es la migración, no la matemática. Hay claves en carteras, dispositivos
hardware, copias de seguridad y hojas impresas en manos de gente a la que no se podrá
localizar toda. Las firmas nuevas son más grandes y más lentas, lo que cambia formatos y
costes. Para un libro mayor, la pregunta que merece hacerse ahora no es qué algoritmo: es
si el sistema puede cambiar de algoritmo siquiera sin reescribir su historia. Esa propiedad
tiene nombre, agilidad criptográfica, y es barata de diseñar desde el principio y cara de
meter después.

Y la afirmación a la que resistirse, en ambas direcciones: la computación cuántica no va a
acabar discretamente con las cadenas de bloques, y esto tampoco es nada. Es una dependencia
conocida, fechada y arreglable en un componente, con un recambio en la estantería y una
migración que nadie ha hecho todavía.
