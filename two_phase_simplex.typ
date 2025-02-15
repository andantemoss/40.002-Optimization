#import "@preview/problemst:0.1.1": pset

#show: pset.with(
  class: "Optimization: Simplex Method",
  student: "Kenneth Koh",
  title: "Two Phase Simplex",
  // date: datetime.today(),
  // collaborators: ("Ben Bitdiddle", "Louis Reasoner")
)

// #set text(font: "Cambria", size: 12.4pt)
#set text(size: 12pt)

#show math.equation: set text(font: "Cambria Math")

#let deriv(num, dnm)=[$ (d num) / (d dnm) $]

#let colblue(x) = text(fill: blue, $#x$)
#let colgr(x) = text(fill: olive, $#x$)
#let blockq = block.with(
   inset: 8pt, radius: 4pt, fill: rgb("#f3f3f3"), stroke: (left: 5pt + black), 
)
#let blockq_green = blockq.with(stroke: (left: 5pt + green))
#let blockq_blue = blockq.with(stroke: (left: 5pt + blue))


The reason why we use a simplex method, and not some other method like finding derivative is because the derivative is never 0 within the feasible region.

We start with an original linear program:

$
  min quad -x_1-x_2 \
  "s.t" quad x_1+x_2 >=& 10 \
   x_1 - x_2 = &4 \
   x_2 <=& 10 \
   x_1, x_2 >=& 0

$

We convert it to standard form and add some slack variables:

#set rect(
  inset: 8pt,
  fill: rgb("#f8f8fb"),
  width: 100%,
)

#grid(
  columns: (2fr, 1fr),
  rows: (auto),
  gutter: 3pt,
  rect[
$
  min quad -x_1-x_2 \
  "s.t" quad x_1+&x_2 -x_3  &= 10 \
   x_1 - &x_2 &= 4 \
   &x_2 + #h(1cm) x_4 &= 10 \

   x_1, &x_2, x_3, x_4 &= 0
$],
  rect[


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

  ]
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

= Solving auxiliary problem (Phase I)

Our new objective function is $bold(c^') = (0,0, 0,0,1,1)$, since we set all basic variables to 1 and non-basic variables to 0. 

#blockq_green[Basic Vars form the identity matrix in the original tableau]

#blockq_blue[Non-Basic Vars are set to 0 and are params to adjust to improve solution during optimization]


We can also $bold(c^'_B) = mat(y_1; y_2; x_4)^' = (1, 1, 0)$, which are basic variables from the objective function of our $colblue("auxiliary problem")$ 

== Finding Reduced Costs $bold(macron(c)^')$
The aim of finding reduced costs is to re-express the cost vector $bold(c^')$ in terms of nonbasic variables only, which brings us closer to the original problem

The formula is: $bold(macron(c)^') = bold(c^') - bold(c^'_B) bold(B^(-1) A)$

$
  bold(macron(c)^') &= (0,0,0,0,1,1) - (1,1,0) mat(1,0 ,0; 0,1, 0; 0,0,1)^(-1) mat(1, 1, -1, 0, 1, 0; -1, 1, 0, 0, 0, 1; 0, 1, 0, 1, 0, 0) \ 
  &= (0,0,0,0,1, 1) - (0, 2, -1, 0, 1, 1) \
  &= (0, -2, 1, 0, 0, 0)
$

== Calculating new Objective Value
The formula is $bold(c^'_B) bold(B^(-1)) bold(b)$
$
  bold(c^'_B) bold(B^(-1)) bold(b) &= (1, 1, 0) dot mat(1,0 ,0; 0,1, 0; 0,0,1)^(-1) dot mat(10;4;10) \
  &= (1, 1, 0) dot mat(10;4;10) \ 
  &= 10 + 4 = 14

$

#pagebreak()
== Begin our Simplex Algorithm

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
  [$#h(0.2cm)$ $colblue(-)14$],[0], [-2],[1],[0], [0],[0],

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

== Row Operations

=== $y_2$ leaves the basis, $x_2$ enters the basis
We do the following row operations to ensure every variable except $x_2$ is equal to 0


#set rect(
  inset: 8pt,
  fill: rgb("#f8f8fb"),
  width: 100%,
)

#grid(
  columns: (2fr, 1fr),
  rows: (auto),
  gutter: 3pt,
  rect[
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
  [$colblue(bold(x_2))$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  6],[1], [0],[0],[1], [0],[-1],
  
)
  ],
  rect[
    $
      R_0 -> R_0 + 2R_2 \
      R_1 -> R_1 - R_2 \
      R_3 -> R_3 - R_2
    $
  ],
)
$t^* = min{6/2, 6/1}=6/2 = 3$. 

#blockq[
   ⚠️ Notice, that we ignore finding minimum variable for the col with negative numbers
]



=== $x_1$ enters the basis, and $y_1$ leaves basis.

#grid(
  columns: (2fr, 1fr),
  rows: (auto),
  gutter: 3pt,
  rect[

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
  ],
  rect[
$
  R_0 -> R_0 + R_1 \
  R_1 -> R_1 / 2 \
  R_2 -> R_2 + R_1 \
  R_3 -> R_3 - R_1
$
  ]
)

Since all our variables have non-negative reduced costs, the current Basic Feasible Solution is optimal, and our BFS is $(x_1, x_2, x_3, x_4) = (3,7,0,3)$

= Substitute BFS back into original problem (Phase II)

The original objective function is $bold(c^') = (-1,-1,0,0,0)$

== Finding Reduced Costs

#blockq_blue[The reduced cost of a Basic Variable is always 0, we simply need to find reduced cost of #strong[non-basic decision variable]]

$
bold(macron(c)^') &= bold(c^') - bold(c^'_B) bold(B^(-1) A) \
$



=== Finding $bold(B^(-1))$

We do so by identifying the columns of the identity matrix at the start of Phase I which are ($y_1, y_2, x_4$). Then we look at the same cols belonging to these variables after the transformations. Hence:
$
bold(B^(-1)) = mat(1,0 ,0; -1,1, 0; 0,1,1)^(-1)
= mat(1/2, -1/2 ,0; 1/2,1/2, 0; -1/2,-1/2,1)
$

In this case they are variables $y_1, y_2 "and" x_4 "(in that order)"$ 


=== Finding $bold(c^'_B) $
We know that the final basic variables as shown in the left column of the table are $x_1, x_2 "and" x_4$ in that order. We thus refer back to the table which showed the original problem, and use that to "fill up the values". 

Hence, we get $(-1, -1, 0)$


== Solving for Reduced Cost for $bold(macron(c)^')$

$
bold(macron(c)^') &= (-1,-1,0,0,0) - (-1, -1, 0) dot mat(1/2, -1/2 ,0; 1/2,1/2, 0; -1/2,-1/2,1) dot mat(1, 1, -1, 0, 1, 0; -1, 1, 0, 0, 0, 1; 0, 1, 0, 1, 0, 0) \ 

&= (-1,-1,0,0,0) - (-1, -1, 0) dot mat(1, 0, -0.5, 0, 0.5, -0.5; 0, 1, -0.5, 0, 0.5, 0.5; 0, 0, 0.5, 1, -0.5, -0.5) \

&= (-1,-1,0,0,0) - (-1, -1, 1, 0, -1, 0) \ 

&= (0, 0, -1, 0 , 1, 0)

$


== Calculating our new objective value

$
bold(c^'_B) bold(B^(-1)) bold(b) &= (-1, -1, 0) mat(1/2, -1/2 ,0; 1/2,1/2, 0; -1/2,-1/2,1) dot mat(10; 4; 10) \ 
&= (-1, -1, 0) dot mat(3; 7; 3) \ 
&= -1(3) -1(7) = -10
$


Hence, our new objective value is -10.


Our tableau now looks like this, where we drop all the other auxiliary variables $y_1,  y_2$.

#show table.cell.where(y: 0): strong
#set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  fill: none,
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
    [$x_4$],
  ),
  [$#h(0.2cm)$ -10],[0], [0],[-1],[0], 

  [$x_1$ 3],[1], [0],[-1/2],[0], 
  [$x_2$  7],[0], [1],[-1/2],[0], 
  [$x_4$  3],[0], [0],[1/2],[1], 
  
)


We can continue to simplify this tableau. $ t^* = min{3/(1/2)} = 6$

== Simplex Algorithm again..

=== $x_3$ enters the basis, $x_4$ leaves the basis.



