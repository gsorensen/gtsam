function S = pp_style()
%PP_STYLE Plot style of the PARNAV papers (BLEDAR, calibration, CS/DF).
%   Okabe-Ito palette, LaTeX text, axis font 16, legend 13 above the plot
%   in one row without a box, line widths 1.2 (error) / 0.8, and the 3-sigma
%   bound as a shaded band (FaceAlpha 0.25) in the line colour, as in
%   parnav-scripts/post_processing/plot_new_df_cs_results.m.
S.palette = [hex2rgb_('#009e73'); hex2rgb_('#cc79a7'); hex2rgb_('#0072b2'); ...
             hex2rgb_('#e69f00'); hex2rgb_('#56b4e9'); hex2rgb_('#d55e00'); ...
             hex2rgb_('#f0e442'); hex2rgb_('#000000')];
% Fixed colours of the four filters (the same in every figure).
S.combo_keys   = {'SE3+CB', 'SE3+GM', 'SE23+CB', 'SE23+GM'};
S.combo_labels = {'SE(3)+CB', 'SE(3)+GM', 'SE$_2$(3)+CB', 'SE$_2$(3)+GM'};
S.combo_colors = S.palette(1:4, :);
S.axis_font_size   = 16;
S.legend_font_size = 13;
S.legend_num_columns = 4;
S.line_w_main  = 1.2;
S.line_w_sigma = 0.8;
S.sigma_alpha  = 0.25;
% Alpha of one of n overlapping bands, so that the n bands stack to sigma_alpha.
% Points per line in a figure (pp_decimate), for small vector PDFs.
S.max_points   = 1500;   % error lines (min/max per bin keeps spikes)
S.max_points_band = 400; % 3-sigma bands (smooth)
S.band_alpha   = @(n) 1 - (1 - S.sigma_alpha)^(1 / max(n, 1));
S.fig_width  = 900;
S.fig_height = 600;
% Background of the GNSS outages (dark grey, as in the Python figures).
S.outage_color = [0.25 0.25 0.25];
S.outage_alpha = 0.18;
end

function c = hex2rgb_(h)
h = char(h);
c = [hex2dec(h(2:3)) hex2dec(h(4:5)) hex2dec(h(6:7))] / 255;
end
