#import "@preview/problemst:0.1.1": pset

#show: pset.with(
  class: "Optimization: Simplex Method",
  student: "Kenneth Koh",
  title: "Two Phase Simplex",
  // date: datetime.today(),
  // collaborators: ("Ben Bitdiddle", "Louis Reasoner")
)

// #set text(font: "Cambria", size: 12.4pt)
#set text(size: 11.5pt)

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
  "s.t" quad x_1+&x_2 -x_3  &>= 10 \
   x_1 - &x_2 &= 4 \
   &x_2 + #h(1cm) x_4 &<= 10 \

   x_1, &x_2, x_3, x_4 &>= 0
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



However, there is no identity matrix present, thus no basic feasible solution available. We introduce two more auxiliary variables $y_1$ and $y_2$ such that we create an identity matrix

We aim to minimise

$
  min quad y_1 &+ y_2 \
  "s.t" quad x_1+&x_2 -x_3 #h(1.3cm) +y_1   &= 10 \
   x_1 - &x_2 #h(3.5cm) + y_2 &= 4 \
   &x_2 + #h(1cm) x_4 &= 10 \

   x_1, &x_2, x_3, x_4, y_1, y_2 &>= 0
$

Our tableau looks as such:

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
  [$quad bold(??)$],[0], [0],[0],[0], [1],[1],

  [$y_1$ 10],[1], [1],[-1],[0], [1],[0],
  [$y_2$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  10],[0], [1],[0],[1], [0],[0],
  
)

However, this is clearly incorrect! Our ("tight") basic variables $y_1$, $y_2$ and $x_4$ should have reduced costs of 0, however as we can see $y_1=1$ and $y_2=1$, otherwise, it means that the constraints of the problem are violated. We thus need to address this:

= Finding New Reduced Costs for Phase I

== Method 0: Row Operations (Faster 🚀)

#grid(
  columns: (2.2fr, 0.8fr, 2.2fr),
  rows: (auto),
  gutter: 2pt,
  rect[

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
  [$quad$ 0],[0], [0],[0],[0], [1],[1],

  [$y_1$ 10],[1], [1],[-1],[0], [1],[0],
  [$y_2$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  10],[0], [1],[0],[1], [0],[0],
  
)
  ], rect[
    \
    #sym.arrow.r.long

    \
    $R_0 - R_1$\
    $R_0-R_2$
  ], rect[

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
  [$quad$-14],[0], [-2],[1],[0], [0],[0],

  [$y_1$ 10],[1], [1],[-1],[0], [1],[0],
  [$y_2$  4],[-1], [1],[0],[0], [0],[1],
  [$x_4$  10],[0], [1],[0],[1], [0],[0],
  
)
  ])

We have achieved a valid tableau :)

== Method 1: Reduced Costs
Our new objective function is $bold(c^') = (0,0,0,0,1,1)$, since we are trying to minimise the auxiliary variables. To obtain $bold(c^'_B) = (y_1, y_2, x_4) = (1, 1, 0)$, which are basic variables from the objective function of our $colblue("auxiliary problem")$ 

#blockq_green[Basic Vars are "tight variables" which form the identity matrix in the original tableau]

#blockq_blue[Non-Basic Vars are "loose variables" in the sense that they are parameters to adjust to  improve solution during optimization]


=== Finding Reduced Costs $bold(macron(c)^')$
The aim of finding reduced costs is to re-express the cost vector $bold(c^')$ in terms of nonbasic variables only, which brings us closer to the original problem

The formula is: $bold(macron(c)^') = bold(c^') - bold(c^'_B) bold(B^(-1) A)$

$
  bold(macron(c)^') &= (0,0,0,0,1,1) - (1,1,0) mat(1,0 ,0; 0,1, 0; 0,0,1)^(-1) mat(1, 1, -1, 0, 1, 0; -1, 1, 0, 0, 0, 1; 0, 1, 0, 1, 0, 0) \ 
  &= (0,0,0,0,1, 1) - (0, 2, -1, 0, 1, 1) \
  &= (0, -2, 1, 0, 0, 0)
$

=== Calculating new Objective Value
The formula is $bold(c^'_B) bold(B^(-1)) bold(b)$
$
  bold(c^'_B) bold(B^(-1)) bold(b) &= (1, 1, 0) dot mat(1,0 ,0; 0,1, 0; 0,0,1)^(-1) dot mat(10;4;10) \
  &= (1, 1, 0) dot mat(10;4;10) \ 
  &= 10 + 4 = 14

$


#pagebreak()
= Solving auxiliary problem (Phase I)

#blockq[Conceptually, Phase I allows us to find a BFS for our original problem, which we can start with, since the trivial solution of the origin $x_1 = x_2 = 0$ is not within the feasible region.

\
Additionally, if we are still unable to find a BFS using auxiliary variables, this means that the original problem is *unfeasible*.]

== Begin our Row Reductions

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

We choose to perform row operations on $x_2$ since although it has a negative coefficient, the cols have positive coefficients, indicating that there we can further *_minimise_* the obj. function.

=== Determining the Row to use as pivot (value remains as 1)
We perform the minimum ratio test:
$
  t^* = min{10/1, 4/1, 10/1} = 4/1
$
Conceptually, this check prevents us from inadvertently causing a basic variable to become negative (those with a larger ratio), which would violate the non-negativity constraints aka exceed the feasible region. 
(recall that all basic variables  $bold(B)^(-1) bold(b) >= 0$ ) 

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

The Initial LP is feasible since our objective value = 0, which tells us that we no longer need the auxiliary variables

= Substitute BFS back into original problem (Phase II)


== Finding Reduced Costs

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

#blockq_blue[Although it might seem strange that the auxiliary variables are still present here, cuz *_technically speaking_* Phase II should not have the auxiliary vars, one can think of $bold(B^(-1))$ as the "conversion factor", which helps to convert the original problem to a solvable one.]

=== Finding $bold(c^'_B) $
The original objective function is $bold(c^') = (x_1, x_2, x_3, x_4) = (-1,-1,0,0)$

We know that the final basic variables as shown in the left column of the table are $x_1, x_2 "and" x_4$ in that order. Thus, rearranging $bold(c^')$, we get $bold(c^'_b)=(x_1, x_2, x_4)=(-1, -1, 0)$

=== Finding $bold(A)$
It is the tableau left untouched from the original problem. We get $mat(1, 1, -1, 0; -1, 1, 0, 0; 0, 1, 0, 1)$. The extra auxiliary variables are not present. 

== Solving for Reduced Cost for $bold(macron(c)^')$

$
bold(macron(c)^') &= (-1,-1,0,0) - (-1, -1, 0) dot mat(1/2, -1/2 ,0; 1/2,1/2, 0; -1/2,-1/2,1) dot mat(1, 1, -1, 0; -1, 1, 0, 0; 0, 1, 0, 1) \ 

&= (-1,-1,0,0) - (-1, -1, 0) dot mat(1, 0, -0.5, 0; 0, 1, -0.5, 0; 0, 0, 0.5, 1) quad "(this is the Phase I final tableau - "bold(B^(-1)A) ")"\

&= (-1,-1,0,0) - (-1, -1, 1, 0) \ 

&= (0, 0, -1, 0)

$


== Calculating our new objective value

$
-bold(c^'_B) bold(B^(-1)) bold(b) &= -(-1, -1, 0) mat(1/2, -1/2 ,0; 1/2,1/2, 0; -1/2,-1/2,1) dot mat(10; 4; 10) \ 
&= (1, 1, 0) dot mat(3; 7; 3) \ 
&= 1(3) + 1(7) = 10
$


Hence, our new objective value is 10.


Our tableau now looks like this, where we drop all the other auxiliary variables $y_1,  y_2$.


#grid(
  columns: (2.2fr, 1fr, 1.7fr),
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
    if x == 3 { green },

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
  [$quad$ 10],[0], [0],[-1],[0], 

  [$x_1$ 3],[1], [0],[-1/2],[0], 
  [$x_2$  7],[0], [1],[-1/2],[0], 
  [$x_4$  3],[0], [0],[1/2],[1], 
  
)

$ wide t^* = min{3/(1/2)} = 6$ \
Hence $x_4$ leaves the basis, $x_3$ enters.
],
rect[
  $R_3 -> 2R_3$\
  $R_2 -> R_2 + R_3 $\
  $R_1 -> R_1 + R_3$ \
  $R_0 -> R_0 + 2R_3$
],
rect[
  #set table(
  stroke: (x, y) => if (y == 0 or y==1) {
    (bottom: 0.7pt + black)
  } else if (x == 0) {
   (right: 0.7pt + black)
  },
  fill: (x, y) => {  },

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
  [$quad$ 16],[0], [0],[0],[2], 

  [$x_1$ 6],[1], [0],[0],[1], 
  [$x_2$ 10],[0], [1],[0],[1], 
  [$x_3$  6],[0], [0],[1],[2], 
  
)
])




= Other FAQs

Conceptually, we dont need to care whether we choose the Dantzig's Pivot Rule (choose the most negative variable) to do row operations on or use Bland's Rule (the lowest index). As long as we stick with the rule throughout, we should be fine.

Dantzig's Pivot Rule - Mathematically, since we are trying to minimise a function, we look for the coefficient which has the greatest effect on minimising the function.
