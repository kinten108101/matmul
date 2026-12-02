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

The algorithm proceeds as follows. We iterate over M and N, which equals to two for-loops. We calculate each cell $O_(i,j)$, which requires accessing $A_(i,:)$ and $B_(:,j)$, such that

$
&"for" ("int" i = 0; i < M; i++)#nl
&#h(4pt) "for" ("int" j = 0; j < K; j++)#nl
&#h(4pt) #h(4pt);
$

Finally, the algorithm is used as a library function

$
&"ret" = "matmul"(a, M, N, , N, K, c)#nl
&"if" ("ret" eq.not 0) {#nl
&#h(4pt) "goto" "err"#nl
&}#nl
$
