#set text(size: 12pt)
#set page(margin: 2cm)

#let colgr(x) = text(fill: olive, $#x$)
#let blockq = block.with(
   inset: 8pt, radius: 4pt, fill: rgb("#f3f3f3"), stroke: (left: 5pt + black), 
)
#let blockq_green = blockq.with(stroke: (left: 5pt + green))
#let blockq_blue = blockq.with(stroke: (left: 5pt + blue))


#align(center, text(23pt)[
  *Two Phase Simplex Method*
])

We start with an original linear program:

$
  min quad -x_1-x_2 \
  "s.t" quad x_1+x_2 >=& 10 \
   x_1 - x_2 = &4 \
   x_2 <=& 10 \
   x_1, x_2 >=& 0

$

We convert it to standard form and add some slack variables:

$
  min quad -x_1-x_2 \
  "s.t" quad x_1+&x_2 -x_3  &= 10 \
   x_1 - &x_2 &= 4 \
   &x_2 + #h(1cm) x_4 &= 10 \

   x_1, &x_2, x_3, x_4 &= 0
$

#show table.cell.where(y: 0): strong
#set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  
  align: (x, y) => (
    if x > 0 { center }
    else { left }
  )
)

#table(
  columns: 5,
  table.header(
    [],
    [$x_1$],
    [$x_2$],
    [$x_3$],
    [$x_4$]
  ),
  [$#h(0.2cm) bold(??)$],[-1], [-1],[0],[0], 
  [$y_1$ 10],[1], [1],[-1],[0], 
  [$y_2$  4],[-1], [1],[0],[0], 
  [$x_4$  10],[0], [1],[0],[1], 
  
)


However, there is no identity matrix present, thus no basic feasible solution available. We need to try another method:

We introduce two more auxiliary variables $y_1$ and $y_2$ such that we create an identity matrix

$
  min quad y_1 &+ y_2 \
  "s.t" quad x_1+&x_2 -x_3 #h(1.3cm) +y_1   &= 10 \
   x_1 - &x_2 #h(3.5cm) + y_2 &= 4 \
   &x_2 + #h(1cm) x_4 &= 10 \

   x_1, &x_2, x_3, x_4, y_1, y_2 &= 0
$

Hence our new solution is $(y_1, y_2, x_4)=(10, 4, 10)$



#show table.cell.where(y: 0): strong
#set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  
  align: (x, y) => (
    if x > 0 { center }
    else { left }
  )
)

#table(
  columns: 7,
  table.header(
    [],
    [$x_1$],
    [$x_2$],
    [$x_3$],
    [$x_4$],
    [$y_1$],
    [$y_2$],
  ),
  [$#h(0.2cm) bold(??)$],[0], [0],[0],[0], [1],[1],

  [$y_1$ 10],[1], [1],[-1],[0], [1],[0],
  [$y_2$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  10],[0], [1],[0],[1], [0],[0],
  
)

#pagebreak()
= Phase 1: Solving auxiliary problem

#blockq_green[Basic variables have non zero values in current solution, and are directly calculated from constraints]

#blockq_blue[Non-Basic variables are set to 0 and are parameters which can be adjusted to improve solution during optimization]


Meanwhile, our new objective function is $bold(c^') = (0,0,0,1,1)$, since we set all basic variables to 1 and non-basic variables to 0. 

$bold(c^'_B) = (1, 1, 0)$

=== Finding Reduced Costs $bold(macron(c)^')$
The aim of finding reduced costs is to re-express the cost vector $bold(c^')$ in terms of nonbasic variables only, which brings us closer to the original problem

The formula is: $bold(macron(c)^') = bold(c^') - bold(c^'_B) bold(B^(-1) A)$

$
  bold(macron(c)^') &= (0,0,0,1,1) - (1,1,0) mat(1,0 ,0; 0,1, 0; 0,0,1)^(-1) mat(1, 1, -1, 0, 1, 0; -1, 1, 0, 0, 0, 1; 0, 1, 0, 1, 0, 0) \ 
  &= (0,0,0,1, 1) - (0, 2, -1, 0, 1, 1) \
  &= (0, -2, 1, 0, 0, 0)
$

=== Now, we used the new BFS obtained to begin our Simplex Algorithm

#show table.cell.where(y: 0): strong
#set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  fill: (x, y) =>
    if x == 2 { green },
  align: (x, y) => (
    if x > 0 { center }
    else { left }
  )
)

#table(
  columns: 7,
  table.header(
    [],
    [$x_1$],
    [$x_2$],
    [$x_3$],
    [$x_4$],
    [$y_1$],
    [$y_2$],
  ),
  [$#h(0.2cm)$ -14],[0], [-2],[1],[0], [0],[0],

  [$y_1$ 10],[1], [1],[-1],[0], [1],[0],
  [$y_2$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  10],[0], [1],[0],[1], [0],[0],
  
)

We choose to perform row operations on $x_2$ since although it has a negative coefficient, the cols have positive coefficients, indicating that there is still an optimal solution.

=== Determining the Row to use as pivot (value remains as 1)
Mathematically, since we are trying to minimise a function, we look for the coefficient which has the least effect on the function.
$
  t^* = min{10/1, 4/1, 10/1} = 4/1
$
We thus keep the 2nd row which currently stores variable $y_2$.

=== Row Operations
==== Operation 1:
$x_2$ enters the basis. We do the following row operations to ensure every variable except $x_2$ is equal to 0

$
  R_0 -> R_0 + 2R_2 \
  R_1 -> R_1 - R_2 \
  R_3 -> R_3 - R_2
$


#set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  fill: (x, y) =>
    if x == 2 { green },

  align: (x, y) => (
    if x > 0 { center }
    else { left }
  )
)
#table(
  columns: 7,
  table.header(
    [],
    [$x_1$],
    [$x_2$],
    [$x_3$],
    [$x_4$],
    [$y_1$],
    [$y_2$],
  ),
  [$#h(0.2cm)$ -6],[-2], [0],[1],[0], [0],[2],

  [$y_1$ 6],[2], [0],[-1],[0], [1],[-1],
  [$colgr(bold(x_2))$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  6],[1], [0],[0],[1], [0],[-1],
  
)

==== Operation 2:
Now, $x_1$ enters the basis, and $y_1$ leaves basis. $t^* = min{6/2, 6/1}=6/2 = 3$. 

#blockq[
   ⚠️ Notice, that we ignore finding minimum variable for the col with negative numbers
]

We do the following row operations:

$
  R_0 -> R_0 + R_1 \
  R_1 -> R_1 / 2 \
  R_2 -> R_2 + R_1 \
  R_3 -> R_3 - R_1
$

#set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  fill: (x, y) =>
    if x == 1 { green },

  align: (x, y) => (
    if x > 0 { center }
    else { left }
  )
)
#table(
  columns: 7,
  table.header(
    [],
    [$x_1$],
    [$x_2$],
    [$x_3$],
    [$x_4$],
    [$y_1$],
    [$y_2$],
  ),
  [$#h(0.2cm)$ 0],[0], [0],[0],[0], [0],[1],

  [$colgr(bold(x_1))$ 3],[1], [0],[-1/2],[0], [1/2],[-1/2],
  [$x_2$  7],[0], [1],[-1/2],[0], [1/2],[1/2],
  [$x_4$  3],[0], [0],[1/2],[1], [-1/2],[-1/2],
  
)

From this we can ?? prove that this the original LP is feasible, and our Basic Feasible Solution is $(x_1, x_2, x_3, x_4) = (3,7,0,3)$

= Phase 2: Substitute BFS back into original objective function

Firstly, we find the original objective function $bold(c^') = (-1,-1,0,0,0)$

#table(
  columns: 5,
  table.header(
    [],
    [$x_1$],
    [$x_2$],
    [$x_3$],
    [$x_4$],
  ),
  [$#h(0.2cm)$ ?],[0], [0],[-1],[0], 

  [$colgr(bold(x_1))$ 3],[1], [0],[-1/2],[0], 
  [$x_2$  7],[0], [1],[-1/2],[0], 
  [$x_4$  3],[0], [0],[1/2],[1], 
  
)

Since the reduced cost of a Basic Variable is always 0, we simply need to find reduced cost of #strong[non-basic decision variable]. Since the only non-basic DV is $x_3$:

$
bold(macron(c_3)^') &= bold(c_3^') - bold(c^'_B) bold(B^(-1) A_3) \
$

=== Finding $bold(B^(-1))$

But first, we need to find $bold(B^(-1))$: 

- We do so by finding the original basic variables which are those with the identity matrix at the end of phase I. Then we look at the same variables (or cols belonging to those variables) after the transformations.


Clearly then:
$
bold(B^(-1)) = mat(1,0 ,0; -1,1, 0; 0,1,1)^(-1)
= mat(1/2, -1/2 ,0; 1/2,1/2, 0; -1/2,-1/2,1)
$

In this case they are variables $y_1, y_2 "and" x_4 "(in that order)"$ 

=== Finding $bold(A_3)$
We look at the column of the initial matrix which corresponds to $x_3$

=== Finding $bold(c^'_B) $
This one is more tricky. How do we get $(-1, -1, 0)$? We use the original objective functionn which was $min -x_1-x_2$ , and convert into the correct vector form

== Solving for Reduced Cost

$
&= 0 - (-1, -1, 0) mat(1,0 ,0; -1,1, 0; 0,1,1)^(-1) mat(-1;0;0) \
&= 0 - (-1, -1, 0) mat(-1/2;-1/2;1/2) \
& = -1
$

Since we are not optimum yet we can clearly continue with row operations

== Calculating our new objective value
Hence, our new objective value is $-1(3) -1(7) = -10$