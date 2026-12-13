#!/bin/sh
# Testes de integração do ARA 389 (o núcleo Scilab tem os seus próprios).
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
BIN="$DIR/bin/ara389"
falhas=0

confere() {
    # confere <descrição> <texto esperado> <saída>
    case "$3" in
        *"$2"*) echo "ok - $1" ;;
        *) echo "FALHOU - $1 (esperava: $2)"; falhas=$((falhas + 1)) ;;
    esac
}

confere "--version" "ARA 389 1.0.0" "$("$BIN" --version)"
confere "ajuda" "grafico" "$("$BIN" ajuda)"
confere "vc intervalos" "Intervalos na reta: VC = 2" "$("$BIN" vc)"
confere "vc retângulos" "Retângulos no plano: VC = 4" "$("$BIN" vc)"
confere "sauer" "Pi(m) <= 57" "$("$BIN" vc)"
confere "pac finito" "m >= 199" "$("$BIN" pac)"
confere "pac vc" "m >= 369" "$("$BIN" pac)"
confere "hoeffding" "m >= 738" "$("$BIN" pac)"
confere "folga vapnik" "0.182320" "$("$BIN" pac)"
confere "rademacher exato" "0.739583" "$("$BIN" rademacher)"
confere "kernel rbf" "0.367879" "$("$BIN" kernels)"
confere "gram psd" "PSD" "$("$BIN" kernels)"
confere "margem svm" "4.242641" "$("$BIN" svm)"
confere "vies" "Viés-variância" "$("$BIN" vies)"
confere "api resumo" '"vc_retangulos":4' "$("$BIN" api resumo)"
confere "api pac" '"pac_vc_d4":369' "$("$BIN" api pac 1000)"
confere "api svm" '"largura_margem":4.242641' "$("$BIN" api svm)"
confere "pagina" "caderno" "$("$BIN" pagina | tr 'A-Z' 'a-z' | head -c 4000)"
confere "grafico svg" "</svg>" "$("$BIN" grafico)"

# demo determinística: duas execuções, mesmo MD5
d1=$("$BIN" demo | md5sum | cut -d' ' -f1)
d2=$("$BIN" demo | md5sum | cut -d' ' -f1)
if [ "$d1" = "$d2" ]; then
    echo "ok - demo determinística ($d1)"
else
    echo "FALHOU - demo determinística ($d1 != $d2)"
    falhas=$((falhas + 1))
fi

# gráfico idêntico ao versionado
if "$BIN" grafico | cmp -s - "$DIR/assets/grafico.svg"; then
    echo "ok - grafico.svg idêntico ao do núcleo"
else
    echo "FALHOU - grafico.svg difere do núcleo"
    falhas=$((falhas + 1))
fi

# testes internos do núcleo Scilab
saida_testes=$("$BIN" testes)
echo "$saida_testes"
confere "testes internos" "TESTES:" "$saida_testes"
case "$saida_testes" in
    *FALHOU*) falhas=$((falhas + 1)) ;;
esac

if [ "$falhas" -ne 0 ]; then
    echo "INTEGRAÇÃO: $falhas falha(s)"
    exit 1
fi
echo "INTEGRAÇÃO: tudo ok"
