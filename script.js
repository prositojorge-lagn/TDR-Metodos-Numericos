
"use strict";

const $=id=>document.getElementById(id);
let grafica=null;

const ejemplos={
polynomial:["x^5-x-1",1,2,1.5],
trigonometric:["cos(x)-x",0,1,0.5],
exponential:["exp(x)-3",0,2,1],
logarithmic:["ln(x)-2",1,10,5]
};

function formato(n){
if(typeof n!=="number" || !Number.isFinite(n)) return "—";
if(n===0 || Object.is(n,-0)) return "0";
if(Math.abs(n)<0.000001 || Math.abs(n)>=10000000) return n.toExponential(6);
return Number(n.toPrecision(10)).toString();
}

function modo(nombre){
return document.querySelector('input[name="'+nombre+'"]:checked').value;
}

function numero(id){
const valor=$(id).value.trim();
const n=Number(valor);
if(!valor || !Number.isFinite(n)) throw Error("Introduce un número válido en "+id);
return n;
}

function info(id,texto){
$(id).textContent=texto;
}

function errorEntrada(texto){
$("inputError").textContent=texto;
$("inputError").hidden=!texto;
}

function actualizarModos(){
const manualB=modo("bisectionMode")==="manual";
const manualN=modo("newtonMode")==="manual";
$("bisectionManual").hidden=!manualB;
$("newtonManual").hidden=!manualN;
info("bisectionChoice",manualB?
"Introduce los extremos del intervalo que quieras investigar.":
"El programa buscará varias raíces reales mediante intervalos con cambio de signo o detección directa de ceros.");
info("newtonChoice",manualN?
"Introduce el valor inicial desde el que comenzará Newton-Raphson.":
"El programa probará distintos valores iniciales y agrupará las aproximaciones que correspondan a una misma raíz.");
}

function prepararFuncion(){
if(typeof math==="undefined") throw Error("No se ha cargado la biblioteca matemática. Comprueba tu conexión a Internet.");

let expresion=$("functionInput").value.trim().replace(/\bln\s*\(/gi,"log(");
if(!expresion || expresion.length>200) throw Error("Introduce una función válida de hasta 200 caracteres.");

const arbol=math.parse(expresion);
const permitidos=new Set(["x","pi","e","sin","cos","tan","asin","acos","atan","sinh","cosh","tanh","exp","log","log10","sqrt","abs","floor","ceil","round"]);
const funciones=new Set(["sin","cos","tan","asin","acos","atan","sinh","cosh","tanh","exp","log","log10","sqrt","abs","floor","ceil","round"]);

arbol.traverse(nodo=>{
if(nodo.isAssignmentNode || nodo.isFunctionAssignmentNode || nodo.isAccessorNode || nodo.isIndexNode || nodo.isArrayNode || nodo.isObjectNode || nodo.isBlockNode || nodo.isConditionalNode || nodo.isRangeNode || nodo.isRelationalNode) throw Error("La función contiene una operación no permitida.");
if(nodo.isSymbolNode && !permitidos.has(nodo.name)) throw Error("Símbolo no reconocido: "+nodo.name);
if(nodo.isFunctionNode && (!nodo.fn.isSymbolNode || !funciones.has(nodo.fn.name))) throw Error("Función matemática no reconocida.");
if(nodo.isOperatorNode && !["+","-","*","/","^"].includes(nodo.op)) throw Error("Operador matemático no permitido.");
});

const compilada=arbol.compile();
let derivada=null;

try{
derivada=math.derivative(arbol,"x").compile();
}catch(e){
derivada=null;
}

function evaluar(compilacion,x){
const resultado=compilacion.evaluate({x});
if(typeof resultado!=="number" || !Number.isFinite(resultado)) throw Error("Valor no real o no definido.");
return resultado;
}

return {
f:x=>evaluar(compilada,x),
df:derivada?x=>evaluar(derivada,x):null
};
}

function valorSeguro(f,x){
try{
const y=f(x);
return Number.isFinite(y)?y:null;
}catch(e){
return null;
}
}

function crearContador(f,df){
const contador={funcion:0,derivada:0,busqueda:0,total:0};

const funcion=x=>{
contador.funcion++;
contador.total++;
return f(x);
};

const derivada=df?x=>{
contador.derivada++;
contador.total++;
return df(x);
}:null;

const funcionBusqueda=x=>{
contador.busqueda++;
return funcion(x);
};

return {funcion,derivada,funcionBusqueda,contador};
}

function calcularBiseccion(f,a,b,tolerancia,maximo){
const filas=[];
let raiz=null,error=null;

if(!(a<b)) return {ok:false,raiz,error,filas,mensaje:"El extremo a debe ser menor que b."};

let fa=valorSeguro(f,a);
let fb=valorSeguro(f,b);

if(fa===null || fb===null) return {ok:false,raiz,error,filas,mensaje:"La función no tiene valores reales válidos en alguno de los extremos."};

if(fa===0 || fb===0) return {
ok:true,raiz:fa===0?a:b,error:0,filas,
mensaje:"Uno de los extremos es una raíz exacta."
};

if(Math.sign(fa)===Math.sign(fb)) return {
ok:false,raiz,error,filas,
mensaje:"Los extremos tienen el mismo signo. Bisección necesita un intervalo con cambio de signo."
};

for(let i=1;i<=maximo;i++){
const medio=a+(b-a)/2;
const fm=valorSeguro(f,medio);

if(fm===null) return {ok:false,raiz,error,filas,mensaje:"La función no pudo evaluarse dentro del intervalo. Puede existir una discontinuidad."};

raiz=medio;
error=(b-a)/2;
filas.push([i,a,b,medio,fm,error]);

if(fm===0) return {ok:true,raiz,error:0,filas,mensaje:"Se encontró una raíz exacta en el punto medio."};

if(error<=tolerancia) return {
ok:true,raiz,error,filas,
mensaje:"Se alcanzó la precisión solicitada para el intervalo. La estimación presupone continuidad."
};

if(medio===a || medio===b) return {
ok:false,raiz,error,filas,
mensaje:"Se alcanzó el límite de precisión numérica del ordenador."
};

if(Math.sign(fa)===Math.sign(fm)){
a=medio;
fa=fm;
}else{
b=medio;
fb=fm;
}
}

return {ok:false,raiz,error,filas,mensaje:"Se alcanzó el máximo de iteraciones sin conseguir la precisión solicitada."};
}

function calcularNewton(f,df,x,tolerancia,maximo){
const filas=[];
let error=null;
let ultimoCambio=null;

if(!df) return {
ok:false,raiz:null,error,filas,
mensaje:"No se pudo calcular automáticamente la derivada de esta función."
};

for(let i=1;i<=maximo;i++){
const fx=valorSeguro(f,x);

if(fx===null) return {
ok:false,raiz:x,error,filas,
mensaje:"La función no está definida en una aproximación."
};

error=Math.abs(fx);

if(fx===0) return {
ok:true,raiz:x,error:0,filas,
mensaje:"Se encontró una raíz exacta: f(x) = 0."
};

if(error<=tolerancia && ultimoCambio!==null && ultimoCambio<=tolerancia) return {
ok:true,raiz:x,error,filas,
mensaje:"Convergencia: el residuo y el cambio entre aproximaciones cumplen la precisión solicitada. Residuo: "+formato(error)+". Último cambio: "+formato(ultimoCambio)+"."
};

const dx=valorSeguro(df,x);

if(dx===null) return {
ok:false,raiz:x,error,filas,
mensaje:"La derivada no está definida en una aproximación."
};

if(Math.abs(dx)<1e-14) return {
ok:false,raiz:x,error,filas,
mensaje:"La derivada es cero o demasiado pequeña. Newton-Raphson no puede continuar de forma fiable."
};

const siguiente=x-fx/dx;

if(!Number.isFinite(siguiente)) return {
ok:false,raiz:x,error,filas,
mensaje:"El cálculo produjo un valor no finito."
};

const cambio=Math.abs(siguiente-x);
filas.push([i,x,fx,dx,siguiente,cambio]);
x=siguiente;
ultimoCambio=cambio;

const nuevoValor=valorSeguro(f,x);

if(nuevoValor===null) return {
ok:false,raiz:x,error:null,filas,
mensaje:"La nueva aproximación está fuera del dominio de la función."
};

error=Math.abs(nuevoValor);

if(nuevoValor===0) return {
ok:true,raiz:x,error:0,filas,
mensaje:"Se encontró una raíz exacta después de "+i+" iteraciones."
};

if(error<=tolerancia && cambio<=tolerancia) return {
ok:true,raiz:x,error,filas,
mensaje:"Convergencia: el residuo y el cambio entre aproximaciones cumplen la precisión solicitada. Residuo: "+formato(error)+". Último cambio: "+formato(cambio)+"."
};

if(cambio===0) return {
ok:false,raiz:x,error,filas,
mensaje:"Las aproximaciones dejaron de cambiar antes de cumplir ambos criterios de convergencia."
};

if(Math.abs(x)>1e12) return {
ok:false,raiz:x,error,filas,
mensaje:"Las aproximaciones crecieron demasiado. Posible divergencia."
};
}

return {
ok:false,raiz:x,error,filas,
mensaje:"Se alcanzó el máximo de iteraciones sin cumplir los criterios de convergencia."
};
}

function distanciaRaices(a,b,tolerancia){
const escala=Math.max(1,Math.abs(a),Math.abs(b));
const margen=Math.max(1e-8,tolerancia*10,1e-9*escala);
return Math.abs(a-b)<=margen;
}

function agregarRaiz(lista,resultado,tolerancia,preferirMenosIteraciones=false){
if(!resultado.ok || !Number.isFinite(resultado.raiz)) return;

const repetida=lista.findIndex(item=>distanciaRaices(item.raiz,resultado.raiz,tolerancia));

if(repetida<0){
lista.push(resultado);
return;
}

const anterior=lista[repetida];

if(preferirMenosIteraciones){
const nuevasIteraciones=resultado.filas.length;
const anterioresIteraciones=anterior.filas.length;

if(nuevasIteraciones<anterioresIteraciones ||
(nuevasIteraciones===anterioresIteraciones &&
(resultado.error??Infinity)<(anterior.error??Infinity))){
lista[repetida]=resultado;
}
}else if((resultado.error??Infinity)<(anterior.error??Infinity)){
lista[repetida]=resultado;
}
}

function buscarVariasBiseccion(f,fBusqueda,tolerancia,maximo){
const encontradas=[];
const pasos=[0.1,0.25,0.5,1,2,5];

for(const paso of pasos){
const cantidad=Math.round(100/paso);

for(let i=-cantidad;i<cantidad;i++){
const a=i*paso;
const b=(i+1)*paso;

const fa=valorSeguro(fBusqueda,a);
const fb=valorSeguro(fBusqueda,b);

if(fa===null || fb===null) continue;

if(fa===0 || fb===0 || Math.sign(fa)!==Math.sign(fb)){
const resultado=calcularBiseccion(f,a,b,tolerancia,maximo);

if(resultado.ok){
const residual=valorSeguro(f,resultado.raiz);

if(residual!==null && Math.abs(residual)<=Math.max(1e-7,Math.sqrt(tolerancia))){
agregarRaiz(encontradas,resultado,tolerancia);
}
}
}
}
}

encontradas.sort((a,b)=>a.raiz-b.raiz);
return encontradas;
}

function buscarVariasNewton(f,df,tolerancia,maximo){
const encontradas=[];
if(!df) return encontradas;

const inicios=[];

for(let i=-100;i<=100;i++) inicios.push(i);
for(let i=-40;i<=40;i++) inicios.push(i*0.25);

for(const x of inicios){
const resultado=calcularNewton(f,df,x,tolerancia,maximo);

if(!resultado.ok) continue;

const residual=valorSeguro(f,resultado.raiz);

if(residual!==null && Math.abs(residual)<=tolerancia){
resultado.inicio=x;
agregarRaiz(encontradas,resultado,tolerancia,true);
}
}

encontradas.sort((a,b)=>a.raiz-b.raiz);
return encontradas;
}

function empaquetar(resultados,metodo){
if(!resultados.length) return {
ok:false,
raiz:null,
error:null,
filas:[],
raices:[],
mensaje:metodo==="biseccion"?
"La búsqueda automática no encontró raíces con intervalos adecuados en el rango explorado.":
"La búsqueda automática no encontró valores iniciales que cumplieran los criterios de convergencia dentro del rango explorado."
};

const total=resultados.reduce((s,r)=>s+r.filas.length,0);

let mensaje="Se encontraron "+resultados.length+
" raíces reales distintas mediante una búsqueda numérica limitada. No se garantiza que sean todas. Iteraciones totales de las soluciones mostradas: "+total+".";

if(metodo==="newton"){
mensaje+=" Las aproximaciones suficientemente próximas se agrupan como una misma raíz. Para cada grupo se conserva el resultado con menos iteraciones entre los puntos iniciales probados.";
}

return {
ok:true,
raiz:resultados[0].raiz,
error:resultados[0].error,
filas:[],
raices:resultados,
mensaje
};
}

function raicesDe(resultado){
if(!resultado) return [];
if(Array.isArray(resultado.raices)) return resultado.raices;
return resultado.ok?[resultado]:[];
}

function textoRaices(resultado){
const raices=raicesDe(resultado);
return raices.length?raices.map(r=>formato(r.raiz)).join(" ; "):"No encontrada";
}

function iteracionesDe(resultado){
if(!resultado) return 0;

if(Array.isArray(resultado.raices)){
return resultado.raices.reduce((total,r)=>total+r.filas.length,0);
}

return resultado.filas.length;
}

function agregarExplicacionEvaluaciones(resultado,contador,metodo,automatico){
if(!resultado) return;

resultado.evaluaciones=contador.total;
resultado.evaluacionesFuncion=contador.funcion;
resultado.evaluacionesDerivada=contador.derivada;
resultado.evaluacionesBusqueda=contador.busqueda;

let explicacion="";

if(metodo==="biseccion"){
explicacion=" Evaluaciones de la función: "+contador.funcion+".";

if(automatico){
explicacion+=" De ellas, "+contador.busqueda+" corresponden a la exploración inicial de intervalos.";

if(resultado.ok && iteracionesDe(resultado)===0){
explicacion+=" Las raíces mostradas se detectaron directamente en los extremos de los intervalos. Por eso aparecen 0 iteraciones de bisección, aunque el programa sí realizó cálculos para buscarlas.";
}else{
explicacion+=" Las evaluaciones de búsqueda no se cuentan como iteraciones de bisección.";
}

explicacion+=" Las raíces sin cambio de signo pueden pasar inadvertidas si la búsqueda no evalúa exactamente el cero.";
}else if(resultado.ok && iteracionesDe(resultado)===0){
explicacion+=" No se necesitó dividir el intervalo porque uno de sus extremos ya era una raíz exacta.";
}
}

if(metodo==="newton"){
explicacion=" Evaluaciones de la función: "+contador.funcion+
". Evaluaciones de la derivada: "+contador.derivada+".";

if(automatico){
explicacion+=" Estos valores incluyen las pruebas de distintos puntos iniciales, no solamente las iteraciones de las raíces finalmente mostradas.";
}

if(resultado.ok && iteracionesDe(resultado)===0){
explicacion+=" Se encontraron raíces exactas que ya estaban en los valores iniciales.";
}
}

resultado.mensaje+=explicacion;
}

function actualizarResultado(prefijo,resultado){
const estado=$(prefijo+"Status");
estado.textContent=resultado.ok?"Convergencia":"Sin convergencia";
estado.className="result-badge "+(resultado.ok?"success":"failed");

const automatico=Array.isArray(resultado.raices);
const tituloRaiz=$(prefijo+"Root").parentElement.querySelector("span");

if(tituloRaiz) tituloRaiz.textContent=automatico?"Raíces reales encontradas":"Raíz aproximada";

const sinRaiz=!resultado.ok && resultado.filas.length===0;

$(prefijo+"Root").textContent=automatico?
textoRaices(resultado):
(sinRaiz?"No encontrada":formato(resultado.raiz));

$(prefijo+"Iterations").textContent=iteracionesDe(resultado);

$(prefijo+"Error").textContent=automatico?
(resultado.ok?"Ver tabla de iteraciones":"—"):
formato(resultado.error);

$(prefijo+"Convergence").textContent=resultado.ok?"Sí":"No";
$(prefijo+"Diagnostic").textContent=resultado.mensaje;
}

function limpiarResultado(prefijo){
const estado=$(prefijo+"Status");
const tituloRaiz=$(prefijo+"Root").parentElement.querySelector("span");

if(tituloRaiz) tituloRaiz.textContent="Raíz aproximada";

estado.textContent="Sin ejecutar";
estado.className="result-badge pending";

for(const campo of ["Root","Iterations","Error","Convergence"]){
$(prefijo+campo).textContent="—";
}

$(prefijo+"Diagnostic").textContent="Todavía no se ha ejecutado el método.";
}

function actualizarTabla(id,resultado){
const cuerpo=$(id).querySelector("tbody");
cuerpo.replaceChildren();

const grupos=raicesDe(resultado);

if(!grupos.length && resultado && resultado.filas.length){
grupos.push(resultado);
}

if(!grupos.length){
const fila=document.createElement("tr");
const celda=document.createElement("td");
celda.colSpan=6;
celda.textContent="No hay iteraciones disponibles.";
fila.appendChild(celda);
cuerpo.appendChild(fila);
return;
}

for(const grupo of grupos){
if(Array.isArray(resultado.raices)){
const encabezado=document.createElement("tr");
const celda=document.createElement("td");
celda.colSpan=6;

let texto="Raíz: "+formato(grupo.raiz)+
" | Iteraciones: "+grupo.filas.length+
" | "+(id==="bisectionTable"?"Error estimado: ":"Residuo: ")+formato(grupo.error);

if(id==="newtonTable" && Number.isFinite(grupo.inicio)){
texto+=" | Valor inicial seleccionado: "+formato(grupo.inicio);
}

celda.textContent=texto;
celda.style.fontWeight="bold";
encabezado.appendChild(celda);
cuerpo.appendChild(encabezado);
}

if(!grupo.filas.length){
const fila=document.createElement("tr");
const celda=document.createElement("td");
celda.colSpan=6;
celda.textContent="Raíz detectada sin iteraciones.";
fila.appendChild(celda);
cuerpo.appendChild(fila);
}

for(const datos of grupo.filas){
const fila=document.createElement("tr");

for(const valor of datos){
const celda=document.createElement("td");
celda.textContent=formato(valor);
fila.appendChild(celda);
}

cuerpo.appendChild(fila);
}
}
}

function actualizarComparacion(biseccion,newton){
const cuerpo=$("comparisonTable").querySelector("tbody");
cuerpo.replaceChildren();

const filas=[
["Raíces reales encontradas",biseccion?textoRaices(biseccion):"—",newton?textoRaices(newton):"—"],
["Cantidad de raíces",biseccion?raicesDe(biseccion).length:"—",newton?raicesDe(newton).length:"—"],
["Iteraciones de las soluciones mostradas",biseccion?iteracionesDe(biseccion):"—",newton?iteracionesDe(newton):"—"],
["Evaluaciones de la función",biseccion?biseccion.evaluacionesFuncion:"—",newton?newton.evaluacionesFuncion:"—"],
["Evaluaciones de la derivada",biseccion?biseccion.evaluacionesDerivada:"—",newton?newton.evaluacionesDerivada:"—"],
["Evaluaciones totales",biseccion?biseccion.evaluaciones:"—",newton?newton.evaluaciones:"—"],
["Error estimado / Residuo",biseccion?(biseccion.raices?"Ver tabla":formato(biseccion.error)):"—",newton?(newton.raices?"Ver tabla":formato(newton.error)):"—"],
["Convergencia",biseccion?(biseccion.ok?"Sí":"No"):"—",newton?(newton.ok?"Sí":"No"):"—"]
];

for(const valores of filas){
const fila=document.createElement("tr");

for(const valor of valores){
const celda=document.createElement("td");
celda.textContent=String(valor);
fila.appendChild(celda);
}

cuerpo.appendChild(fila);
}

let mensaje="Ejecuta ambos métodos para realizar una comparación completa.";

if(biseccion && newton){
const rb=raicesDe(biseccion);
const rn=raicesDe(newton);

if(rb.length && rn.length){
mensaje="Bisección encontró "+rb.length+" raíz/raíces y Newton-Raphson encontró "+rn.length+".";
}else{
mensaje="Al menos uno de los métodos no encontró raíces con los parámetros o la búsqueda utilizados.";
}

mensaje+=" Las iteraciones indican los pasos de los métodos, mientras que las evaluaciones cuentan las veces que el programa calculó la función o su derivada. En automático se incluyen las pruebas de búsqueda, incluso las que no terminaron en una raíz mostrada. Por tanto, no debemos comparar únicamente las iteraciones para decidir qué método requirió menos trabajo. Las búsquedas numéricas no garantizan encontrar todas las raíces.";
}

info("comparisonMessage",mensaje);
}

function dibujarGrafica(f,biseccion,newton,puntos){
if(typeof Chart==="undefined"){
info("chartMessage","No se cargó la biblioteca de gráficas. Comprueba tu conexión a Internet.");
return;
}

const xs=puntos.filter(Number.isFinite);

for(const resultado of [biseccion,newton]){
for(const r of raicesDe(resultado)) xs.push(r.raiz);
}

if(!xs.length) xs.push(-2,2);

const minimo=Math.min(...xs);
const maximo=Math.max(...xs);
const rango=Math.max(maximo-minimo,2);

let desde=Math.max(-100000,minimo-rango*0.3);
let hasta=Math.min(100000,maximo+rango*0.3);

if(!(desde<hasta)){
desde=-5;
hasta=5;
}

const puntosGrafica=[];
const valoresY=[];

for(let i=0;i<=350;i++){
const x=desde+(hasta-desde)*i/350;
const y=valorSeguro(f,x);
puntosGrafica.push({x,y});
if(y!==null) valoresY.push(y);
}

if(!valoresY.length){
info("chartMessage","No se encontraron valores reales para representar la función.");

if(grafica){
grafica.destroy();
grafica=null;
}
return;
}

valoresY.sort((a,b)=>a-b);

const bajo=valoresY[Math.floor((valoresY.length-1)*0.05)];
const alto=valoresY[Math.floor((valoresY.length-1)*0.95)];
const escala=Math.max(alto-bajo,1);

const datasets=[{
label:"f(x)",
data:puntosGrafica,
borderColor:"#315bea",
pointRadius:0,
showLine:true,
spanGaps:false,
borderWidth:2
}];

for(const [resultado,nombre,color] of [
[biseccion,"Bisección","#159b72"],
[newton,"Newton-Raphson","#e6a23c"]
]){
const datos=raicesDe(resultado)
.map(r=>({x:r.raiz,y:valorSeguro(f,r.raiz)}))
.filter(p=>p.y!==null);

if(datos.length){
datasets.push({
label:nombre,
data:datos,
backgroundColor:color,
borderColor:color,
pointRadius:7,
showLine:false
});
}
}

if(grafica) grafica.destroy();

grafica=new Chart($("functionChart"),{
type:"scatter",
data:{datasets},
options:{
responsive:true,
maintainAspectRatio:false,
animation:false,
plugins:{
legend:{position:"bottom"}
},
scales:{
x:{
type:"linear",
min:desde,
max:hasta,
title:{display:true,text:"x"}
},
y:{
min:Math.min(0,bajo-0.2*escala),
max:Math.max(0,alto+0.2*escala),
title:{display:true,text:"f(x)"}
}
}
}
});

info("chartMessage","Gráfica de la función entre "+formato(desde)+" y "+formato(hasta)+". Los puntos muestran las raíces reales encontradas.");
}

function ejecutar(tipo){
errorEntrada("");

let f,df,tolerancia,maximo;

try{
const funcion=prepararFuncion();
f=funcion.f;
df=funcion.df;
tolerancia=numero("tolerance");
maximo=numero("maxIterations");

if(tolerancia<1e-12) throw Error("Introduce una precisión mayor o igual que 0.000000000001.");

if(!Number.isInteger(maximo) || maximo<1 || maximo>1000){
throw Error("El máximo de iteraciones debe ser un entero entre 1 y 1000.");
}
}catch(e){
errorEntrada(e.message);
return;
}

const ejecutarB=tipo!=="newton";
const ejecutarN=tipo!=="biseccion";
const automaticoB=modo("bisectionMode")==="auto";
const automaticoN=modo("newtonMode")==="auto";

let resultadoB=null;
let resultadoN=null;
let a=null,b=null,x0=null;

try{
if(ejecutarB){
const medidorB=crearContador(f,null);

if(automaticoB){
resultadoB=empaquetar(
buscarVariasBiseccion(
medidorB.funcion,
medidorB.funcionBusqueda,
tolerancia,
maximo
),
"biseccion"
);

info("bisectionChoice",
"Búsqueda automática entre −100 y 100. Raíces encontradas: "+
textoRaices(resultadoB)+
". Puede haber otras raíces que no se hayan detectado."
);
}else{
a=numero("lowerBound");
b=numero("upperBound");

resultadoB=calcularBiseccion(
medidorB.funcion,
a,b,tolerancia,maximo
);

info("bisectionChoice","Intervalo manual: ["+formato(a)+", "+formato(b)+"].");
}

agregarExplicacionEvaluaciones(
resultadoB,
medidorB.contador,
"biseccion",
automaticoB
);
}

if(ejecutarN){
const medidorN=crearContador(f,df);

if(automaticoN){
resultadoN=empaquetar(
buscarVariasNewton(
medidorN.funcion,
medidorN.derivada,
tolerancia,
maximo
),
"newton"
);

info("newtonChoice",
"Búsqueda automática con distintos valores iniciales entre −100 y 100. Raíces encontradas: "+
textoRaices(resultadoN)+
". Las aproximaciones próximas se agrupan y para cada raíz se conserva el resultado con menos iteraciones entre los puntos probados."
);
}else{
x0=numero("initialValue");

resultadoN=calcularNewton(
medidorN.funcion,
medidorN.derivada,
x0,
tolerancia,
maximo
);

info("newtonChoice","Valor inicial manual: x₀ = "+formato(x0));
}

agregarExplicacionEvaluaciones(
resultadoN,
medidorN.contador,
"newton",
automaticoN
);
}
}catch(e){
errorEntrada(e.message);
return;
}

if(ejecutarB){
actualizarResultado("bisection",resultadoB);
actualizarTabla("bisectionTable",resultadoB);
}else{
limpiarResultado("bisection");
actualizarTabla("bisectionTable",null);
}

if(ejecutarN){
actualizarResultado("newton",resultadoN);
actualizarTabla("newtonTable",resultadoN);
}else{
limpiarResultado("newton");
actualizarTabla("newtonTable",null);
}

actualizarComparacion(resultadoB,resultadoN);
dibujarGrafica(f,resultadoB,resultadoN,[a,b,x0].filter(v=>v!==null));
}

function restablecer(){
const ejemplo=ejemplos.polynomial;

$("functionInput").value=ejemplo[0];
$("lowerBound").value=ejemplo[1];
$("upperBound").value=ejemplo[2];
$("initialValue").value=ejemplo[3];
$("tolerance").value="0.0001";
$("maxIterations").value="100";

document.querySelector('input[name="bisectionMode"][value="auto"]').checked=true;
document.querySelector('input[name="newtonMode"][value="auto"]').checked=true;

actualizarModos();
errorEntrada("");
limpiarResultado("bisection");
limpiarResultado("newton");
actualizarTabla("bisectionTable",null);
actualizarTabla("newtonTable",null);
actualizarComparacion(null,null);

if(grafica){
grafica.destroy();
grafica=null;
}

info("chartMessage","Ejecuta un método para visualizar sus resultados.");
}

document.querySelectorAll(
'input[name="bisectionMode"],input[name="newtonMode"]'
).forEach(radio=>radio.addEventListener("change",actualizarModos));

$("runBoth").addEventListener("click",()=>ejecutar("ambos"));
$("runBisection").addEventListener("click",()=>ejecutar("biseccion"));
$("runNewton").addEventListener("click",()=>ejecutar("newton"));
$("resetButton").addEventListener("click",restablecer);

document.querySelectorAll("[data-example]").forEach(boton=>boton.addEventListener("click",()=>{
const ejemplo=ejemplos[boton.dataset.example];
if(!ejemplo) return;

$("functionInput").value=ejemplo[0];
$("lowerBound").value=ejemplo[1];
$("upperBound").value=ejemplo[2];
$("initialValue").value=ejemplo[3];

ejecutar("ambos");
}));

actualizarModos();
