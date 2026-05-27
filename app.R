# ---- Libraries ----

library(shiny)
library(tidyverse)
library(cluster)
library(factoextra)
library(palmerpenguins)


# ---- Datasets ----

penguins_df     <- penguins |> drop_na()
penguins_clean  <- penguins_df |> select(bill_length_mm, bill_depth_mm, flipper_length_mm, body_mass_g)
penguins_groups <- as.character(penguins_df$species)

iris_clean  <- iris |> select(Sepal.Length, Sepal.Width, Petal.Length, Petal.Width)
iris_groups <- as.character(iris$Species)

mandibles_raw    <- read.csv("mandibles.csv")
mandibles_groups <- mandibles_raw$Group
mandibles_clean  <- mandibles_raw |> select(X1:X9)

protein_clean <- read.csv("protein.csv", row.names = 1)

datasets <- list(
  "Palmer Penguins"         = penguins_clean,
  "Iris"                    = iris_clean,
  "Dog Mandibles"           = mandibles_clean,
  "European Protein (1973)" = protein_clean
)

true_group_labels <- list(
  "Palmer Penguins" = penguins_groups,
  "Iris"            = iris_groups,
  "Dog Mandibles"   = mandibles_groups
)

compute_purity <- function(clusters, groups) {
  tbl <- table(Cluster = clusters, Group = groups)
  sum(apply(tbl, 1, max)) / length(clusters)
}


# ---- Helper: collapsible info box ----
# Used throughout the UI for expandable explanatory text.

info_box <- function(summary_text, ...) {
  tags$details(
    style = "margin-top: 14px; padding: 8px 14px; background: #f8f9fa;
             border-left: 3px solid #adb5bd; border-radius: 0 2px 2px 0;
             font-size: 0.875em; line-height: 1.55; max-width: 720px;",
    tags$summary(
      style = "cursor: pointer; color: #555; font-weight: 500; user-select: none;",
      summary_text
    ),
    tags$div(style = "margin-top: 8px; color: #444;", ...)
  )
}


# ---- UI ----

ui <- fluidPage(

  titlePanel("Comparing Clustering Algorithms"),

  sidebarLayout(

    sidebarPanel(width = 3,

                 h4("Data"),

                 selectInput("dataset", "Choose a dataset",
                             choices = c(names(datasets), "Upload your own")),

                 conditionalPanel(
                   condition = "input.dataset == 'Upload your own'",
                   fileInput("upload", "Upload a CSV", accept = ".csv")
                 ),

                 uiOutput("var_select"),

                 checkboxInput("scale_data", "Scale variables before clustering", value = TRUE),
                 helpText(style = "font-size: 0.8em; margin-top: 2px;",
                          "Scaling subtracts the mean and divides by the standard deviation for each",
                          "variable. Without it, variables with larger ranges dominate the distance",
                          "calculation regardless of their importance."),

                 conditionalPanel(
                   condition = "['Palmer Penguins','Iris','Dog Mandibles'].includes(input.dataset)",
                   checkboxInput("show_groups", "Reveal true groups", value = FALSE)
                 ),

                 hr(),

                 h4("Algorithm"),

                 selectInput("algorithm", "Clustering method",
                             choices = c("K-means", "Hierarchical", "PAM")),

                 uiOutput("algo_description"),

                 uiOutput("algo_controls")

    ),

    mainPanel(width = 9,

              tabsetPanel(id = "tabs",

                          tabPanel("Cluster Plot",
                                   br(),
                                   plotOutput("cluster_plot", height = "480px"),
                                   br(),
                                   uiOutput("purity_display"),
                                   info_box("About this plot",
                                            tags$p("The axes here are principal components, not your original variables.
                      The algorithm clusters in the full variable space; this plot projects the
                      result into two dimensions so you can see it. PC1 captures the most variance
                      in the data, PC2 the second most. The percentages on the axes tell you how
                      much of the total variance each component represents."),
                                            tags$p("Points close together in this view were similar in the original
                      high-dimensional space. The convex hulls show the extent of each cluster.
                      Overlap between hulls means the clusters are not perfectly separated in
                      this 2D projection -- they may be better separated in the full space,
                      or they may genuinely overlap.")
                                   )
                          ),

                          tabPanel("How Many Clusters?",
                                   br(),
                                   plotOutput("scree_plot", height = "420px"),
                                   br(),
                                   uiOutput("scree_caption")),

                          tabPanel("Dendrogram",
                                   br(),
                                   plotOutput("dendrogram_plot", height = "480px"),
                                   info_box("How to read this",
                                            tags$p("Each leaf at the bottom is one observation. Moving up the tree,
                      branches join when clusters are merged. The height at which two branches
                      meet tells you how dissimilar those clusters were -- higher merges mean
                      more different groups were being combined."),
                                            tags$p("The dashed line shows where the tree is cut to produce k clusters.
                      Look for natural cut points: long vertical segments before a merge suggest
                      a meaningful gap between groups. A cut that falls in a long gap is more
                      defensible than one that splits a tight cluster of merges."),
                                            tags$p("Try changing the linkage method and watch how the shape of the tree
                      changes. Ward's tends to produce balanced, compact trees. Single linkage
                      often produces a lopsided tree with one large cluster that absorbs
                      observations one at a time -- a pattern called chaining.")
                                   )
                          ),

                          tabPanel("Silhouette",
                                   br(),
                                   plotOutput("silhouette_plot", height = "480px"),
                                   info_box("How to read this",
                                            tags$p("Each horizontal bar is one observation. The bar length is its
                      silhouette value: how much more similar that observation is to the other
                      members of its cluster than to the nearest competing cluster."),
                                            tags$ul(
                                              tags$li(strong("Near 1:"), " well-placed. The observation clearly belongs to its cluster."),
                                              tags$li(strong("Near 0:"), " sitting on the boundary between two clusters."),
                                              tags$li(strong("Negative:"), " probably assigned to the wrong cluster.")
                                            ),
                                            tags$p("The dashed vertical line is the average silhouette width for this
                      solution. As a rough guide: below 0.25 suggests weak or no meaningful
                      structure; around 0.5 is reasonable; above 0.7 is strong. Use this
                      alongside the 'How Many Clusters?' tab -- the k with the highest average
                      silhouette is often a good choice.")
                                   )
                          ),

                          tabPanel("Summary",
                                   br(),
                                   tableOutput("summary_table"),
                                   uiOutput("confusion_display")),

                          tabPanel("About",
                                   br(),
                                   div(style = "max-width: 760px;",
                                       uiOutput("about_text")))
              )
    )
  )
)


# ---- Server ----

server <- function(input, output, session) {

  # Show/hide dendrogram tab based on algorithm
  observeEvent(input$algorithm, {
    if (input$algorithm == "Hierarchical") {
      showTab("tabs", "Dendrogram", select = FALSE)
    } else {
      hideTab("tabs", "Dendrogram")
    }
  })

  # Raw data
  raw_data <- reactive({
    if (input$dataset == "Upload your own") {
      req(input$upload)
      read.csv(input$upload$datapath, row.names = 1, check.names = FALSE)
    } else {
      datasets[[input$dataset]]
    }
  })

  # True group labels for current dataset (NULL if none)
  current_groups <- reactive({
    true_group_labels[[input$dataset]]
  })

  # Whether to show groups
  groups_visible <- reactive({
    !is.null(current_groups()) && isTRUE(input$show_groups)
  })

  # Variable selector
  output$var_select <- renderUI({
    df       <- raw_data()
    num_vars <- names(df)[sapply(df, is.numeric)]
    checkboxGroupInput("vars", "Variables to include",
                       choices  = num_vars,
                       selected = num_vars)
  })

  # One-line algorithm description, updates on algorithm change
  output$algo_description <- renderUI({
    desc <- switch(input$algorithm,
                   "K-means"      = "Partitions into k groups by minimizing within-cluster variance. Assumes roughly spherical, similarly-sized clusters.",
                   "Hierarchical" = "Builds a tree of successive merges. No need to specify k in advance -- cut the tree wherever the structure looks natural.",
                   "PAM"          = "Like k-means, but cluster centers are real data points (medoids). More robust to outliers; supports non-Euclidean distances."
    )
    helpText(style = "font-size: 0.8em; font-style: italic; margin-bottom: 6px;", desc)
  })

  # Algorithm-specific controls with inline helpText
  output$algo_controls <- renderUI({
    if (input$algorithm == "K-means") {
      tagList(
        sliderInput("k", "Number of clusters (k)", min = 2, max = 10, value = 3),
        helpText(style = "font-size: 0.8em;",
                 "Not sure what k to use? Try a few values and check the",
                 "'How Many Clusters?' tab for guidance."),
        numericInput("nstart", "Random starts", value = 25, min = 1, max = 100),
        helpText(style = "font-size: 0.8em;",
                 "K-means can get stuck in different solutions depending on its random",
                 "starting point. Running it multiple times and keeping the best result",
                 "guards against this. 25 is usually enough.")
      )
    } else if (input$algorithm == "Hierarchical") {
      tagList(
        sliderInput("k", "Cut tree at k clusters", min = 2, max = 10, value = 3),
        helpText(style = "font-size: 0.8em;",
                 "The full tree is built first, then cut at k groups. Use the Dendrogram",
                 "tab to see where a natural cut might fall."),
        selectInput("linkage", "Linkage method",
                    choices = c("ward.D2", "complete", "average", "single")),
        helpText(style = "font-size: 0.8em;",
                 "How cluster-to-cluster distance is computed as the tree grows.",
                 "Ward's (minimize variance) is usually a good default.",
                 "Complete (max distance) produces compact clusters.",
                 "Single (min distance) is prone to chaining."),
        selectInput("dist_metric", "Distance metric",
                    choices = c("euclidean", "manhattan", "maximum", "canberra")),
        helpText(style = "font-size: 0.8em;",
                 "How distance between individual observations is measured.",
                 "Euclidean is straight-line distance.",
                 "Manhattan sums absolute differences and is less sensitive to large",
                 "values on a single variable.")
      )
    } else {
      tagList(
        sliderInput("k", "Number of clusters (k)", min = 2, max = 10, value = 3),
        helpText(style = "font-size: 0.8em;",
                 "Not sure what k to use? Try a few values and check the",
                 "'How Many Clusters?' tab for guidance."),
        selectInput("dist_metric", "Distance metric",
                    choices = c("euclidean", "manhattan")),
        helpText(style = "font-size: 0.8em;",
                 "Unlike k-means, PAM supports non-Euclidean distances.",
                 "Manhattan sums absolute differences and can be more appropriate",
                 "when large differences on a single variable shouldn't dominate.")
      )
    }
  })

  # Prepared data
  prepped_data <- reactive({
    req(input$vars)
    vars <- intersect(input$vars, names(raw_data()))
    req(length(vars) >= 2)
    df <- raw_data()[, vars, drop = FALSE]
    df <- df[complete.cases(df), , drop = FALSE]
    validate(
      need(nrow(df) >= 10,          "Need at least 10 complete observations."),
      need(length(input$vars) >= 2, "Select at least two variables.")
    )
    mat <- as.matrix(df)
    if (input$scale_data) scale(mat) else mat
  })

  # Distance matrix
  dist_matrix <- reactive({
    req(prepped_data())
    method <- if (input$algorithm == "K-means") "euclidean" else req(input$dist_metric)
    dist(prepped_data(), method = method)
  })

  # Clustering result
  clust_result <- reactive({
    req(prepped_data(), input$k)
    df <- prepped_data()
    if (input$algorithm == "K-means") {
      req(input$nstart)
      set.seed(42)
      kmeans(df, centers = input$k, nstart = input$nstart)
    } else if (input$algorithm == "Hierarchical") {
      req(input$linkage)
      hc       <- hclust(dist_matrix(), method = input$linkage)
      clusters <- cutree(hc, k = input$k)
      list(hclust = hc, clusters = clusters)
    } else {
      req(input$dist_metric)
      pam(df, k = input$k, metric = input$dist_metric)
    }
  })

  # Cluster assignment vector
  cluster_vec <- reactive({
    res <- clust_result()
    if      (input$algorithm == "K-means")      res$cluster
    else if (input$algorithm == "Hierarchical") res$clusters
    else                                        res$clustering
  })


  # -- Cluster plot --

  output$cluster_plot <- renderPlot({
    req(clust_result(), cluster_vec())
    df       <- prepped_data()
    n_used   <- nrow(df)
    clusters <- factor(cluster_vec())
    use_text <- groups_visible() || input$dataset == "European Protein (1973)"

    jco <- c("#0073C2","#EFC000","#868686","#CD534C","#7AA6DC",
             "#003C67","#8F7700","#3B3B3B","#A73030","#4A6990")
    pal <- jco[seq_len(nlevels(clusters))]

    if (use_text) {
      pca     <- prcomp(df, scale. = FALSE)
      pct     <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
      labels  <- if (groups_visible()) current_groups()[seq_len(n_used)] else rownames(df)
      plot_df <- data.frame(Dim1 = pca$x[,1], Dim2 = pca$x[,2],
                            cluster = clusters, label = labels)
      hull_df <- plot_df |>
        group_by(cluster) |>
        slice(chull(Dim1, Dim2))
      ggplot(plot_df, aes(x = Dim1, y = Dim2, color = cluster)) +
        geom_polygon(data = hull_df, aes(fill = cluster, group = cluster),
                     alpha = 0.12, color = NA) +
        geom_text(aes(label = label), size = 3.2) +
        scale_color_manual(values = pal) +
        scale_fill_manual(values = pal, guide = "none") +
        labs(x = paste0("Dim1 (", pct[1], "%)"), y = paste0("Dim2 (", pct[2], "%)"),
             color = "Cluster", title = paste(input$algorithm, "- k =", input$k),
             subtitle = if (groups_visible()) "Labels show true groups" else NULL) +
        theme_minimal(base_size = 13)
    } else {
      fviz_cluster(list(data = df, cluster = clusters),
                   geom = "point", ellipse.type = "convex", palette = "jco",
                   ggtheme = theme_minimal(base_size = 13)) +
        labs(title = paste(input$algorithm, "- k =", input$k))
    }
  })

  # Purity score below cluster plot
  output$purity_display <- renderUI({
    req(cluster_vec())
    if (!groups_visible()) return(NULL)
    n_used <- nrow(prepped_data())
    groups <- current_groups()[seq_len(n_used)]
    purity <- compute_purity(cluster_vec(), groups)
    div(style = "max-width: 520px; padding: 10px; background: #f7f7f7;
                 border-left: 3px solid #2196F3; margin-top: 8px;",
        p(style = "margin: 0; font-size: 1em;",
          strong(paste0("Clustering purity: ", round(purity, 2))),
          paste0(" -- ", round(purity * 100), "% of observations belong to the majority",
                 " true group within their assigned cluster.")
        )
    )
  })


  # -- How Many Clusters? --

  output$scree_plot <- renderPlot({
    req(prepped_data())
    df    <- prepped_data()
    k_seq <- 2:min(10, nrow(df) - 1)

    if (input$algorithm == "K-means") {
      vals     <- sapply(k_seq, function(k) {
        set.seed(42)
        kmeans(df, centers = k, nstart = 25)$tot.withinss
      })
      y_label  <- "Total within-cluster sum of squares (WSS)"
      subtitle <- "Look for the elbow where the rate of decrease flattens out."
    } else {
      d    <- dist_matrix()
      vals <- sapply(k_seq, function(k) {
        cl <- if (input$algorithm == "Hierarchical") {
          req(input$linkage)
          cutree(hclust(d, method = input$linkage), k = k)
        } else {
          req(input$dist_metric)
          pam(df, k = k, metric = input$dist_metric)$clustering
        }
        mean(silhouette(cl, d)[, 3])
      })
      y_label  <- "Average silhouette width"
      subtitle <- "Higher is better. Look for the peak."
    }

    req(input$k)
    plot_df <- data.frame(k = k_seq, value = vals)

    ggplot(plot_df, aes(x = k, y = value)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 3) +
      geom_vline(xintercept = input$k, linetype = "dashed",
                 color = "tomato", linewidth = 0.8) +
      annotate("text", x = input$k, y = min(plot_df$value),
               label = paste("current k =", input$k),
               hjust = -0.15, color = "tomato", size = 3.5) +
      scale_x_continuous(breaks = k_seq) +
      labs(title    = paste("Choosing k -", input$algorithm),
           subtitle = subtitle,
           x = "Number of clusters (k)", y = y_label) +
      theme_minimal(base_size = 13)
  })

  output$scree_caption <- renderUI({
    if (input$algorithm == "K-means") {
      tagList(
        p(style = "color: #444; font-size: 0.9em; max-width: 660px; margin-top: 4px;",
          "Each point shows the total within-cluster sum of squares (WSS) for that value of k.",
          "WSS measures how tightly packed the clusters are -- lower is better.",
          "More clusters always reduces WSS, but at a diminishing return.",
          "The elbow is where adding another cluster stops buying you much.",
          "This is the same logic as a scree plot in PCA."),
        p(style = "color: #444; font-size: 0.9em; max-width: 660px;",
          "The red line shows your current k. If it is well to the right of the elbow,",
          "you may be overfitting -- splitting groups that do not have meaningful separation.",
          "If it is well to the left, you may be merging groups that are genuinely distinct.")
      )
    } else {
      tagList(
        p(style = "color: #444; font-size: 0.9em; max-width: 660px; margin-top: 4px;",
          "Each point shows the average silhouette width for that value of k.",
          "The silhouette measures how well each observation fits its assigned cluster",
          "relative to the nearest competing cluster.",
          "Higher average silhouette means the clustering solution is more coherent."),
        p(style = "color: #444; font-size: 0.9em; max-width: 660px;",
          "Look for the peak -- that k tends to produce the most natural grouping.",
          "A flat curve with no clear peak suggests the data may not have strong",
          "cluster structure at any value of k.")
      )
    }
  })


  # -- Dendrogram (hierarchical only; tab hidden otherwise) --

  output$dendrogram_plot <- renderPlot({
    req(clust_result(), input$k)
    fviz_dend(
      clust_result()$hclust,
      k                 = input$k,
      color_labels_by_k = TRUE,
      rect              = TRUE,
      rect_border       = "jco",
      rect_fill         = TRUE,
      cex               = 0.5,
      main              = paste("Dendrogram -", input$linkage, "linkage - k =", input$k),
      ggtheme           = theme_minimal(base_size = 12)
    )
  })


  # -- Silhouette --

  output$silhouette_plot <- renderPlot({
    req(prepped_data(), cluster_vec())
    sil <- silhouette(cluster_vec(), dist_matrix())
    fviz_silhouette(sil, palette = "jco", ggtheme = theme_minimal(base_size = 13)) +
      labs(title = paste("Silhouette -", input$algorithm, "- k =", input$k))
  })


  # -- Summary table + confusion matrix --

  output$summary_table <- renderTable({
    req(prepped_data(), cluster_vec())
    df <- as.data.frame(prepped_data())
    df$Cluster <- factor(cluster_vec())
    df |>
      group_by(Cluster) |>
      summarise(N = n(),
                across(where(is.numeric), \(x) round(mean(x), 2)),
                .groups = "drop")
  })

  output$confusion_display <- renderUI({
    req(cluster_vec())
    if (!groups_visible()) return(NULL)
    n_used <- nrow(prepped_data())
    groups <- current_groups()[seq_len(n_used)]
    tbl    <- as.data.frame.matrix(table(Cluster = cluster_vec(), `True Group` = groups))
    tbl    <- cbind(Cluster = rownames(tbl), tbl)
    tagList(
      br(),
      h4("Cluster vs True Group"),
      p(style = "color: #555; font-size: 0.9em; max-width: 600px;",
        "Rows are assigned clusters. Columns are true groups. Each cell shows how many",
        "observations from that true group landed in that cluster. A perfect recovery",
        "would have one non-zero cell per row and per column. Look for rows that mix",
        "multiple groups (two groups collapsed into one cluster) or groups that are",
        "split across multiple rows (one group divided between two clusters)."),
      renderTable(tbl, rownames = FALSE)
    )
  })


  # -- About --

  output$about_text <- renderUI({
    tagList(

      h3("What is clustering?"),
      p("Clustering is about finding groups in data without having been told what the groups are.
         You are not predicting a label. You are asking whether the data have natural structure,
         and if so, what that structure looks like. The three methods here -- k-means, hierarchical
         clustering, and PAM -- answer that question in different ways, with different assumptions,
         and with different strengths and weaknesses."),
      p("All three methods are sensitive to scale. If one variable ranges from 0 to 10,000 and
         another ranges from 0 to 1, the first will dominate any distance calculation. Scaling
         subtracts the mean and divides by the standard deviation, putting every variable on
         equal footing. The checkbox in the sidebar does this for you. It is on by default.
         You should have a good reason to turn it off."),

      hr(),
      h3("The datasets"),
      p(strong("Palmer Penguins"), " has four morphometric measurements on 333 penguins across
         three species. The species are known -- use", em("Reveal true groups"), "after clustering
         to see how well the algorithm recovers them."),
      p(strong("Iris"), " has four petal and sepal measurements on 150 specimens across three
         species. One species (setosa) is very well separated from the other two. The other two
         overlap. This makes it a useful test case for seeing what different methods do with
         imperfect separation."),
      p(strong("Dog Mandibles"), " contains nine skull measurements (in mm) on 78 canid specimens
         spanning five groups: modern Thai dogs, prehistoric Thai dogs, golden jackals, cuons, and
         Indian wolves. Cluster blind first, then reveal the true groups. If the clusters match the
         groups, that is evidence the groups are morphologically distinct."),
      p(strong("European Protein (1973)"), " contains average daily protein consumption from nine
         food sources for 25 European countries. There are no known groups. This is purely
         exploratory -- you are looking for structure in the data, not recovering something you
         already know."),

      hr(),
      h3("Clustering purity"),
      p("When true groups are available, the app reports clustering purity. For each cluster,
         purity finds the most common true group among the observations assigned to that cluster.
         It then sums those majority-group counts and divides by the total number of observations."),
      p("A purity of 1.0 means every cluster is perfectly homogeneous. Higher is better, but
         purity has a ceiling problem: more clusters always increases purity, so it should be
         read alongside your chosen k. The confusion table in the Summary tab shows the full
         picture."),

      hr(),
      h3("K-means"),
      p("K-means partitions the data into k groups so that each observation belongs to the
         cluster with the nearest centroid. The centroid is the mean of all points in that cluster.
         The algorithm iterates: assign observations to the nearest centroid, recompute centroids,
         repeat until nothing changes."),
      p("K-means minimizes the total within-cluster sum of squares (WSS) -- the same quantity
         you know from ANOVA. The", em("How Many Clusters?"), "tab plots WSS for different values
         of k. More clusters always reduces WSS, but the elbow is where adding another cluster
         stops buying you much."),
      p("Limitations: assumes roughly spherical, similarly-sized clusters; uses Euclidean distance
         internally; requires you to specify k up front."),

      hr(),
      h3("Hierarchical clustering"),
      p("Hierarchical clustering builds a tree of successive merges. At each step, the two most
         similar clusters are merged. You then cut the tree at k groups. The", em("Dendrogram"),
        "tab shows the full tree."),
      p("The linkage method controls how cluster-to-cluster distance is measured as the tree grows.
         Ward's minimizes within-cluster variance and is usually a good default. Complete linkage
         uses the maximum distance between clusters and tends to produce compact groups. Single
         linkage uses the minimum distance and is prone to chaining. Try them and compare the
         dendrograms."),

      hr(),
      h3("PAM (Partitioning Around Medoids)"),
      p("PAM works like k-means but the cluster center is always a real data point -- the most
         centrally located member of the cluster, called the medoid. This makes PAM more robust
         to outliers, because extreme points rarely qualify as the most central member of a cluster.
         PAM also supports non-Euclidean distance metrics."),

      hr(),
      h3("The silhouette"),
      p("For each observation, the silhouette value is (b - a) / max(a, b), where a is the
         average distance to other members of its cluster and b is the average distance to the
         nearest competing cluster. Values near 1 mean well-placed; near 0 means on a boundary;
         negative means probably misassigned. The average silhouette width is a useful summary
         of overall cluster quality.")
    )
  })
}


# ---- Run ----

shinyApp(ui, server)
