-- rsc-widefloats.lua
-- In two-column mode Pandoc's longtable output is illegal. Rebuild each captioned
-- table as a full-width floating table* with a plain tabular (spans both columns).

local function blocks_to_latex(blocks)
  local s = pandoc.write(pandoc.Pandoc(blocks), 'latex')
  return (s:gsub('%s+$', ''):gsub('^%s+', ''):gsub('\n', ' '))
end

local function align_char(a)
  a = tostring(a)
  if a:match('Right') then return 'r'
  elseif a:match('Center') then return 'c'
  else return 'l' end
end

local function row_to_latex(row)
  local cells = {}
  for _, c in ipairs(row.cells) do
    cells[#cells + 1] = blocks_to_latex(c.contents)
  end
  return table.concat(cells, ' & ') .. ' \\\\'
end

function Table(tbl)
  if not FORMAT:match('latex') then return nil end

  local aligns = {}
  for _, spec in ipairs(tbl.colspecs) do aligns[#aligns + 1] = align_char(spec[1]) end

  -- Emit table* + tabular only; Quarto's crossref injects \caption{\label{...}}
  -- right after \begin{table*}. Do NOT add our own caption/label/placement, or
  -- they double up (stray extra "Table N") and the [..] placement leaks as text.
  local out = {}
  out[#out + 1] = '\\begin{table*}\\centering\\small'
  out[#out + 1] = '\\begin{tabular}{' .. table.concat(aligns) .. '}'
  out[#out + 1] = '\\toprule'
  for _, row in ipairs(tbl.head.rows) do out[#out + 1] = row_to_latex(row) end
  out[#out + 1] = '\\midrule'
  for _, body in ipairs(tbl.bodies) do
    for _, row in ipairs(body.body) do out[#out + 1] = row_to_latex(row) end
  end
  out[#out + 1] = '\\bottomrule'
  out[#out + 1] = '\\end{tabular}'
  out[#out + 1] = '\\end{table*}'

  return pandoc.RawBlock('latex', table.concat(out, '\n'))
end
