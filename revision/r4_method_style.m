function style = r4_method_style(method,legacy_history)
%R4_METHOD_STYLE Stable family colors; BF/AF use solid/dashed lines.
if nargin<2, legacy_history='BF'; end
spec=r4_method_spec(method,legacy_history);
families={'AHALS','HER','HC','HA','HFA','HFB','L-BFGS-B','GN'};
colors=[0.45,0.45,0.45; 0.05,0.05,0.05; 0.00,0.45,0.70; ...
    0.90,0.62,0.00; 0.00,0.60,0.50; 0.80,0.47,0.65; ...
    0.34,0.71,0.91; 0.84,0.37,0.00];
style=struct('color',colors(strcmp(spec.family,families),:),'line_style','-');
if strcmp(spec.history,'AF'), style.line_style='--'; end
if strcmp(spec.family,'AHALS'), style.line_style=':'; end
if strcmp(spec.family,'HER'), style.line_style='-.'; end
end
