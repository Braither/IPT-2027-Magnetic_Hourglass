# Resultados por pregunta

Empieza por la [síntesis que incorpora M.IV](../docs/equipo/Analisis_granular_con_MIV.pdf). La [comparación de campos](sintesis/comparacion_campos.csv) se puede comprobar con [el ejemplo de análisis](../analisis/comprobar.py).

| Pregunta | Evidencia | Alcance |
|---|---|---|
| ¿Cuánto cambia la respuesta con el paso de integración? | [N4](N4/REPORT.md) | 48 corridas, ocho condiciones, dos semillas y tres pasos. |
| ¿Qué efecto tiene la abertura sin campo? | [C0.1](C0/REPORT.md) y [C0.1b](C0b/REPORT.md) | 50 realizaciones. C0.1b reutiliza los mismos datos. |
| ¿Qué cambia con Bo y la orientación? | [M.I](MI/REPORT.md) y [tabla por preparación](MI/realizations.csv) | 135 nuevas y cinco reutilizadas. |
| ¿Cómo se separan fuerza externa y gradiente? | [M.II](MII/INFORME.md) y [realizaciones](MII/realizaciones.csv) | 240 nuevas y 40 controles reutilizados en la comparación. |
| ¿Cómo varían el caudal y la recuperación? | [M.III](MIII/INFORME.md), [caudal](MIII/armonicos_caudal.csv) e [intervenciones](MIII/intervenciones.csv) | 264 nuevas y 80 controles reutilizados. Las 84 intervenciones corresponden a 14 estados con seis ramas. |
| ¿Qué ocurre al variar tamaños, población y campo? | [M.IV](MIV/INFORME_MIV.md), [validación](MIV/resultados_miv/validacion_y_corridas.csv) y [revisión V30](MIV/Auditoria_cruces_V30.csv) | 128 válidas. Tres intentos interrumpidos se registran aparte. |

No sumes las filas de estas tablas como si fueran corridas independientes. Los análisis posteriores comparten controles, y las ramas de intervención parten de estados emparejados. Para el recuento histórico, consulta el inventario de la [presentación](../docs/equipo/Avances_IPT2027_flujo_bloqueo_y_trampas.pdf).

[La síntesis anterior a M.IV](sintesis/Analisis_granular.pdf) y [las pruebas previas de paso temporal](paso_temporal/informe.md) se conservan como antecedentes. Las tablas completas de eventos, las curvas de alta resolución y los registros operativos están en el archivo local.
