# this is one is ok the next is to see what Alex says

library(Matrix)
pkgload::load_all("/home/rierasl/Desktop/MetricGraph") 
#library(MetricGraph)
library(viridis)

# get the functions from the Rmd files
knitr::purl(here::here("all_functions.Rmd"), output = here::here("all_functions.R"))
knitr::purl(here::here("matern_functions.Rmd"), output = here::here("matern_functions.R"))

# load the functions
source(here::here("all_functions.R"))
source(here::here("matern_functions.R"))

# parameters
h <- 1
kappa <- 0.3
sigma <- 1
alpha <- 3
m <- 3
nu <- alpha - 0.5
tau <- sqrt(gamma(nu) / (sigma^2 * kappa^(2*nu) * (4*pi)^(1/2) * gamma(nu + 1/2)))


# This is a function from MetricGraph package that returns a list of edges
edges <- logo_lines() 
# Create a new graph object
graph_initial <- metric_graph$new(edges = edges, perform_merges = TRUE) 
# Build the mesh

graph <- graph_initial$clone()


graph_initial$build_mesh(h = h)

mesh_XY <- graph_initial$mesh$V %>% as.data.frame()


mesh_locations <- graph_initial$get_mesh_locations() %>% 
  as.data.frame() %>% 
  mutate(dummy = 1) %>%
  rename(edge_number = V1, distance_on_edge = V2)

# add mesh locations as observations
graph$add_observations(
  data = mesh_locations,
  normalized = TRUE)

# add observations as vertices
graph$observation_to_vertex()


# graph$build_constraints()
# K1 <- graph$constraints$alpha3$K
# K2 <- buildKirchooffConditioningMatrixCaseAlphaEqualThree(graph)
# Tc <- graph$constraints$alpha3$Tc
# max(abs(K2 %*% t(Tc)))


data <- graph$get_data()

da <- graph$.__enclos_env__$private$data %>% as.data.frame() # this is the same as data

order <- data %>%
  as.data.frame() %>%
  select(.coord_x, .coord_y) %>%
  rename(X = .coord_x, Y = .coord_y)


Approx_Sigma <- fractional_precision_and_observation_matrices(
  graph = graph, 
  kappa = kappa, 
  tau = tau, 
  alpha = alpha, 
  m = m, 
  type_rational_approx = "chebfun",
  type_interp = "spline",
  build_cov = TRUE)



# add mesh locations as observations
# graph$add_observations(
#   data = data %>% mutate(cov = Approx_Sigma[,100]),
#   normalized = TRUE, clear_obs = TRUE)


# graph$plot_function(data = "cov", 
#                     type = "plotly", 
#                     interpolate_plot = FALSE, 
#                     vertex_size = 0)

digits <- 10

idx <- match(
  paste(round(mesh_XY$X, digits), round(mesh_XY$Y, digits)),
  paste(round(order$X, digits), round(order$Y, digits))
)


Approx_Sigma_reordered <- Approx_Sigma[idx, idx]

op <- matern.operators(alpha = alpha, 
                      kappa = kappa, 
                      tau = tau,
                      m = m, 
                      graph = graph_initial)

FEM_Sigma <- covariance_mesh(op)


graph_initial$plot_function(X = Approx_Sigma_reordered[,100],
                            type = "plotly",
                            line_color = "red",
                            interpolate_plot = FALSE,
                            name = "rat",
                            showlegend = TRUE) %>%
  graph_initial$plot_function(X = FEM_Sigma[,100],
                              p = .,
                              type = "plotly",
                              line_color = "green",
                              interpolate_plot = FALSE,
                              name = "FEM",
                              showlegend = TRUE)


L_2_error <- sqrt(as.double(t(graph_initial$mesh$weights)%*%(Approx_Sigma_reordered - FEM_Sigma)^2%*%graph_initial$mesh$weights))


cat(sprintf("L2 error (RAT-TRUE): %.8f\n", L_2_error))



