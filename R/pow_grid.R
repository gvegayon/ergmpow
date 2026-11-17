#########3
# Function to conduct informational power analysis varying both network size
  #and number of networks. Relies on parabar for backend parallelization and 
  #plotly for optional visualization of results
#`x is a desgin formula of prior~ effect sizes
#`n is the number of networks to examine
#`net_sizes is the range of network sizes to examine
#`alpha is the significance level of the tests
#`plot is an optional plotting parameter--whether to return the results as a grid
#`ncores is the number of number of cores to use with parallelization

library(plotly)
library(parabar)

pow_grid<-function(x,
                   n,
                   net_sizes,
                   alpha=0.05,
                   plot=TRUE,
                   ncores=3, 
                  ...){
  stopifnot(is.numeric(n), length(n) >= 1L, all(n > 0), 
            is.numeric(net_sizes), length(net_sizes) >= 1L, all(net_sizes > 0),
            is.numeric(alpha), length(alpha) == 1L, alpha > 0, alpha < 1)
  
  base_prior<-eval(x[[2L]],environment(x))
  x[[2L]]<-as.name("base_prior")
  
  power_for_net<-function(x, n,
                          alpha, i,...){
    prior<<- eval(x[[2L]], environment(x))
    prior$size<<-new_pow_dist("constant",function(k) rep(i, length.out=k), 
                                     list(value=i))
    x[[2L]]<-as.name("prior")
    out_loop<-pow_curve(x,n,alpha, ...)
    out_loop$net_size<-i
    return(out_loop)

  }
  backend <- start_backend(cores = ncores, cluster_type = "psock", backend_type = "async")
  export(backend, variables = c("x", "n", "net_sizes", "alpha","power_for_net",
                                "pow_curve","base_prior"),
         environment())
  set_option("progress_track", TRUE)
  
  # Running the experiments on parallel
  system.time({
    experiments <- par_lapply(
      backend, net_sizes,
      function(i, ...) {
        power_for_net(
          x, n, alpha, i
        )
      }
    )
  })
  
  # Stopping backend--parabar
  stop_backend(backend)
  
  # Collapsing the results
  out_df<-dplyr::bind_rows(experiments)
  
  if(plot){


        fig <- plot_ly(out_df, x = ~n, y = ~net_size, z = ~power,
                       color = ~term, 
                       size = ~ power, sizes = c(10, 250))
        fig <- fig %>% add_markers()
        fig <- fig %>% layout(scene = list(xaxis = list(title = 'Net. Number'),
                                           yaxis = list(title = 'Node Number'),
                                           zaxis = list(title = 'Power')))
      
      print(fig)
    }
  
  
  return(out_df)
}