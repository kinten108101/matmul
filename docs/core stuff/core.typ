The Core algorithm can be symbolically described as $bold("A")bold("B") = bold("A")#(math.circle.filled.tiny)bold("B") = f_#($circle.filled.small$) (bold("A"), bold("B"))$. We translate into a programming language, where the two matrices variables are decomposed into one pointer and two size parameters, each. The function signature of $f_#($circle.filled.small$)$ will be
#footnote[Notice that the convention is height-width instead of width-height.]

#let nl = $ \ &#v(-1em)\ $
$
&"int" "matmul"(#nl
&#h(4pt) "float" ast ast "matA", #h(4pt) "int" h_"matA", #h(4pt) "int" w_"matA", #nl
&#h(4pt) "float" ast ast "matB", #h(4pt) "int" h_"matB", #h(4pt) "int" w_"matB", #nl
&#h(4pt) "float" ast ast "matOutbuf" #nl
&);
$

The algorithm proceeds as follows. 
