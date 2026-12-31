within ThermalSeparation.Media.IdealGasMixtures.BaseClasses;
partial package PartialMedium
  "Partial medium properties (base package of all media packages)"

  // explicit derivative functions for finite element models

  package Choices = ThermalSeparation.Media.IdealGasMixtures.BaseClasses.Choices;
  annotation (Documentation(info="<html>
<p>
<b>PartialMedium</b> is a package and contains all <b>declarations</b> for
a medium. This means that constants, models, and functions
are defined that every medium is supposed to support
(some of them are optional). A medium package
inherits from <b>PartialMedium</b> and provides the
equations for the medium. The details of this package
are described in  
<a href=\"Modelica://Modelica.Media.UsersGuide\">Modelica.Media.UsersGuide</a>.
</p>
</html>
",
 revisions="<html>
  
</html>"));

end PartialMedium;
