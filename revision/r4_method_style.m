function style = r4_method_style(method,legacy_history)
%R4_METHOD_STYLE Family hue, BF/AF line style, and N/E/R marker/tone.
if nargin<2, legacy_history='BF'; end
spec=r4_method_spec(method,legacy_history);
families={'AHALS','HER','HC','HA','HFA','HFB','L-BFGS-B','GN'};
colors=[0.45,0.45,0.45; 0.05,0.05,0.05; 0.00,0.45,0.70; ...
    0.90,0.62,0.00; 0.00,0.60,0.50; 0.80,0.47,0.65; ...
    0.34,0.71,0.91; 0.84,0.37,0.00];
style=struct('color',colors(strcmp(spec.family,families),:),'line_style','-', ...
    'marker','o','fill_color',[0,0,0],'label',spec.display_id);
if strcmp(spec.modification,'E')
    style.color=0.72*style.color; style.marker='^';
elseif strcmp(spec.modification,'R')
    style.color=0.65*style.color+0.35; style.marker='v';
end
if strcmp(spec.history,'AF'), style.line_style='--'; end
switch spec.family
    case 'AHALS', style.line_style=':'; style.marker='+';
    case 'HER', style.line_style='-.'; style.marker='x';
    case 'L-BFGS-B', style.marker='d';
    case 'GN', style.marker='p';
end
style.fill_color=style.color;
if strcmp(spec.history,'AF'), style.fill_color=0.55*style.color+0.45; end
end
