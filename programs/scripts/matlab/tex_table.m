function tex = tex_table(caption, label, colspec, header, body, wide)
%TEX_TABLE A booktabs LaTeX table as text.
%   caption, label, colspec: text of \caption, \label and \begin{tabular}.
%   header, body: lines of the header and the body (cell arrays of text).
%   wide: true for a two-column table* (default false).
if nargin < 6, wide = false; end
env = 'table';
if wide, env = 'table*'; end
lines = [{'% Requires \usepackage{booktabs} and \usepackage{multirow}.'
          ['\begin{' env '}[!t]']
          '\centering'
          '\footnotesize'
          '\setlength{\tabcolsep}{3pt}'
          ['\caption{' caption '}']
          ['\label{' label '}']
          ['\begin{tabular}{' colspec '}']
          '\toprule'}
         header(:)
         {'\midrule'}
         body(:)
         {'\bottomrule'
          '\end{tabular}'
          ['\end{' env '}']
          ''}];
tex = strjoin(lines, newline);
end
