% Gewichtung für die Terme in der Regularisierung. Je größer der Parameter, desto stärker bestraft das
% Funktional einen großen Wert beim zugehörigen Effekt
% -------------------------------------------------------------------------------------------------

function parameter_temp = parameter_Regularisierung2(p1=10,p2=.1,p3=1,p4=1,p5=1.6,p6=.00001)

  % Gewichtungsfaktor für verschiedene Terme in der Regularisierung
  p1_temp = p1;                                                                 % Daten
  p2_temp = p2;                                                                 % Bestrafung großer y-Werte
  p3_temp = p3;                                                                 % Bestrafung horizontaler Änderung
  p4_temp = p4;                                                                 % Bestrafung vertikaler Änderung
  p5_temp = p5;                                                                 % Bestrafung Krümmung (zweite Ableitungen)
  p6_temp = p6;                                                                 % Bestrafung Konzentration in der Mitte
  parameter_temp = [p1_temp,p2_temp,p3_temp,p4_temp,p5_temp,p6_temp];

endfunction
