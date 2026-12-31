within ThermalSeparation.Media.IdealGasMixtures.BaseClasses.Common;
package SingleGasFunctions "Functions of an ideal gas that do not depend on the constants of a medium"
  extends Modelica.Icons.FunctionsPackage;
  import Modelica.Math;

  function h_T "Compute specific enthalpy from temperature and gas data"
    import
      ThermalSeparation.Media.IdealGasMixtures.BaseClasses.Choices;
    extends Modelica.Icons.Function;
    input
      ThermalSeparation.Media.IdealGasMixtures.BaseClasses.Common.DataRecord
      data "Ideal gas data";
    input SI.Temperature T "Temperature";
    input Boolean exclEnthForm
      "If true, enthalpy of formation Hf is not included in specific enthalpy h";
    input Choices.ReferenceEnthalpy.Temp refChoice
      "Choice of reference enthalpy";
    input SI.SpecificEnthalpy h_off
      "User defined offset for reference enthalpy, if referenceChoice = UserDefined";
    output SI.SpecificEnthalpy h "Specific enthalpy at temperature T";
      //     annotation (InlineNoEvent=false, Inline=false,
      //                 derivative(zeroDerivative=data,
      //                            zeroDerivative=exclEnthForm,
      //                            zeroDerivative=refChoice,
      //                            zeroDerivative=h_off) = h_T_der);
  algorithm
    h := smooth(0,(if T < data.Tlimit then data.R_s*((-data.alow[1] + T*(data.
      blow[1] + data.alow[2]*Math.log(T) + T*(1.*data.alow[3] + T*(0.5*data.
      alow[4] + T*(1/3*data.alow[5] + T*(0.25*data.alow[6] + 0.2*data.alow[7]*T))))))
      /T) else data.R_s*((-data.ahigh[1] + T*(data.bhigh[1] + data.ahigh[2]*
      Math.log(T) + T*(1.*data.ahigh[3] + T*(0.5*data.ahigh[4] + T*(1/3*data.
      ahigh[5] + T*(0.25*data.ahigh[6] + 0.2*data.ahigh[7]*T))))))/T)) + (if
      exclEnthForm then -data.Hf else 0.0) + (if (refChoice
       == Choices.ReferenceEnthalpy.ZeroAt0K) then data.H0 else 0.0) + (if
      refChoice == Choices.ReferenceEnthalpy.UserDefined then h_off else
            0.0));

    annotation (Inline=false,smoothOrder=1);
  end h_T;

  function s0_T "Compute specific entropy from temperature and gas data"
    extends Modelica.Icons.Function;
    input
      ThermalSeparation.Media.IdealGasMixtures.BaseClasses.Common.DataRecord
      data "Ideal gas data";
    input SI.Temperature T "Temperature";
    output SI.SpecificEntropy s "Specific entropy at temperature T";
    //    annotation (InlineNoEvent=false);
  algorithm
    s := noEvent(if T < data.Tlimit then data.R_s*(data.blow[2] - 0.5*data.alow[
      1]/(T*T) - data.alow[2]/T + data.alow[3]*Math.log(T) + T*(
      data.alow[4] + T*(0.5*data.alow[5] + T*(1/3*data.alow[6] + 0.25*data.alow[
      7]*T)))) else data.R_s*(data.bhigh[2] - 0.5*data.ahigh[1]/(T*T) - data.
      ahigh[2]/T + data.ahigh[3]*Math.log(T) + T*(data.ahigh[4]
       + T*(0.5*data.ahigh[5] + T*(1/3*data.ahigh[6] + 0.25*data.ahigh[7]*T)))));
  end s0_T;
end SingleGasFunctions;
