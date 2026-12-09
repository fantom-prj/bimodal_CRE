library(ggplot2)
library(shiny)
library(shinydashboard)
library(visNetwork)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggsci)

#===============================================================================


# --- 1. DATA PREPARATION ---
edges=readRDS("edges.rds")
nodes=readRDS("nodes.rds")
expression_data=readRDS("expression.rds")
chromatin_data=readRDS("state.rds")
cluster_info=readRDS("cluster_info.rds")
cluster_info$cluster1=factor(cluster_info$cluster1,levels=c("iPSC_0","iPSC_1","NSC_0", "NSC_1", "NSC_2", "NSC_3", "Neuron_0", "Neuron_1", "Neuron_2","Neuron_3"))
expression_data$cluster1=factor(expression_data$cluster1,levels=c("iPSC_0","iPSC_1","NSC_0", "NSC_1", "NSC_2", "NSC_3", "Neuron_0", "Neuron_1", "Neuron_2","Neuron_3"))

# --- 2. USER INTERFACE ---
ui <- dashboardPage(
  skin = "black",
  dashboardHeader(title = "Bimodal Regulatory Portal"),
  
  # The Sidebar only appears after login
  dashboardSidebar(
    uiOutput("sidebar_ui")
  ),
  
  # The Body switches between Login and the actual Plots
  dashboardBody(
    tags$head(tags$style(HTML("
      #login_box { max-width: 400px; margin: 100px auto; text-align: center; }
    "))),
    uiOutput("body_ui")
  )
)

# --- 3. SERVER LOGIC ---
server <- function(input, output, session) {
  
  USER <- reactiveValues(Logged = FALSE)
  
  # Login Logic
  observeEvent(input$login_btn, {
    if (input$pass == "Fantom6p2") {
      USER$Logged <- TRUE
    } else {
      showNotification("Incorrect Password", type = "error", duration = 3)
    }
  })
  
  # Sidebar UI (Only shows after login)
  output$sidebar_ui <- renderUI({
    req(USER$Logged)
    tagList(
      selectizeInput("search_id", "Search Gene Name:", 
                     choices = NULL),
      hr(),
      selectInput("cutoff_level", "Network Stringency:",
                  choices = c("Level 3 (knee estimate)" = "level3", 
                              "Level 2 (p90 estimate, final)" = "level2", 
                              "Level 1 (p80 estimate)" = "level1"),
                  selected = "level2"), # Start up at level 2
      hr(),
      helpText("Base filter: adjp <= 0.05, dev_ratio >= 0.3"),
      hr(),
      helpText("Edge Color (Effect):"),
      tags$div(style="color:#27ae60; font-weight:bold;", "● Positive (Activation)"),
      tags$div(style="color:#e74c3c; font-weight:bold;", "● Negative (Repression)"),
      hr(),
      helpText("Edge Style (Type):"),
      tags$div(style="color:#808080; font-weight:bold;", "———— Solid (TSS of target)"),
      tags$div(style="color:#808080; font-weight:bold;", "- - - - Dashed (ATAC of target)"),
      hr(),
      helpText("Node Border (Gene Note):"),
      tags$div(style="padding-left:15px; color:#e67e22; font-weight:bold;", "□ Disease Gene"),
      tags$div(style="padding-left:15px; color:#9b59b6; font-weight:bold;", "□ iPSC-Specific"),
      tags$div(style="padding-left:15px; color:#3498db; font-weight:bold;", "□ NSC-Specific"),
      tags$div(style="padding-left:15px; color:#2ecc71; font-weight:bold;", "□ Neuron-Specific"),
      tags$div(style="padding-left:15px; color:#DC0000FF; font-weight:bold;", "□ Super enhancer"),
      hr(),
      downloadButton("downloadData", "Download Sub-network")
    )
  })
  
  # Body UI (Login screen OR Plots)
  output$body_ui <- renderUI({
    if (USER$Logged == FALSE) {
      div(id = "login_box",
          wellPanel(
            h3("Bimodal Portal Login"),
            passwordInput("pass", "Enter Password:"),
            actionButton("login_btn", "Log In", class = "btn-primary")
          )
      )
    } else {
      tabsetPanel(
        tabPanel("Network & Profiles",
                 fluidRow(
                   column(8, box(title = "Network", visNetworkOutput("network_plot", height = "800px"), width = NULL)),
                   column(4, box(title = "Profiles", plotOutput("combined_expr_plots", height = "800px"), width = NULL))
                 ),
                 fluidRow(
                   box(title = "Interaction Table", tableOutput("edge_table"), width = 12)
                 )
        )
      )
    }
  })
  
  observe({
    req(USER$Logged)
    updateSelectizeInput(session, "search_id", 
                         choices = unique(nodes$gene_name[nodes$group == "Promoter"]), 
                         selected = "FYN", server = TRUE)
  })
  
  # A. Sub-network Reactive
  get_subnetwork <- reactive({
    req(input$search_id)
    
    filtered_edges_base <- edges %>%
      filter(case_when(
        input$cutoff_level == "level3" ~ abs(estimate) >= round(cutoff_knee,3),
        input$cutoff_level == "level2" ~ abs(estimate) >= round(cutoff_p90,3),
        TRUE ~ TRUE # Level 1: Level 1: pre filtered at p80
      ))
    
    target_promoter_ids <- nodes %>% dplyr::filter(gene_name == input$search_id, group == "Promoter") %>% dplyr::pull(id)
    to_promoters <- filtered_edges_base %>% dplyr::filter(to %in% target_promoter_ids)
    found_enhancers <- unique(to_promoters$from)
    to_enhancers <- filtered_edges_base %>% dplyr::filter(to %in% found_enhancers)
    
    combined_edges <- rbind(to_promoters, to_enhancers) %>%
      dplyr::distinct() %>%
      dplyr::mutate(
        # 1. COLOR = Effect (Positive/Negative)
        color = case_when(
          estimate > 0 ~ "#27ae60", # Green for Activation
          estimate < 0 ~ "#e74c3c", # Red for Repression
          TRUE         ~ "#808080"  # Grey for Neutral
        ),
        
        # 2. DASHES = Connection Type (ATAC vs TSS)
        dashes = ifelse(connection_type == "ATAC", TRUE, FALSE),
        
        # 3. WIDTH = Strength
        width = abs(estimate) * 5,
        
        # 4. TOOLTIP (Title) - Shows all info on hover
        title = paste0("<b>Type:</b> ", connection_type, 
                       "<br><b>Estimate:</b> ", round(estimate, 3),
                       "<br><b>Effect:</b> ", ifelse(estimate > 0, "Activation", "Repression")),
        
        arrows = "to"
      )
    
    involved_node_ids <- unique(c(combined_edges$from, combined_edges$to, target_promoter_ids))
    
    filtered_nodes <- nodes %>% 
      dplyr::filter(id %in% involved_node_ids) %>%
      dplyr::distinct(id, .keep_all = TRUE) %>% 
      group_by(group) %>%
      dplyr::mutate(
        display_name = case_when(
          group == "Enhancer" ~ paste0("Enh-", row_number()),
          TRUE ~ label), 
        label = display_name) %>% 
      ungroup() %>%
      dplyr::mutate(
        borderWidth = ifelse(note == "Null", 1, 6),
        color.border = case_when(
          grepl("Disease-gene", note, fixed = TRUE) ~ "#e67e22",
          grepl("iPSC-specific", note, fixed = TRUE)    ~ "#9b59b6",
          grepl("NSC-specific", note, fixed = TRUE)     ~ "#3498db",
          grepl("Neuron-specific", note, fixed = TRUE)  ~ "#2ecc71",
          grepl("Super_E", note, fixed = TRUE)  ~ "#DC0000FF",
          TRUE             ~ "#808080"
        ),
        title = paste0("<br><b>Note:</b> ", note)
      )

    edge_metadata <- filtered_nodes %>% dplyr::select(id, display_name,note)
    combined_edges <- combined_edges %>%
      left_join(edge_metadata, by = c("from" = "id")) %>% 
      rename(from_name = display_name, from_note = note) %>%
      left_join(edge_metadata, by = c("to" = "id")) %>% 
      rename(to_name = display_name, to_note = note) %>%
      dplyr::distinct(from, to, connection_type, .keep_all = TRUE)

    list(nodes = filtered_nodes, edges = combined_edges)
  })
  
  # B. Network Map
  output$network_plot <- renderVisNetwork({
    net_data <- get_subnetwork()
    req(net_data$nodes, net_data$edges)
    visNetwork(net_data$nodes, net_data$edges) %>%
      visNodes(shapeProperties = list(useBorderWithImage = TRUE), borderWidthSelected = 10) %>%
      visGroups(groupname = "TF", size = 35, shape = "diamond",color = list(background = "#FF5733", border = NULL, highlight = "#FF5733")) %>%
      visGroups(groupname = "Enhancer", size = 25, shape = "dot",color = list(background = "#FFC300", border = NULL, highlight = "#FFC300")) %>%
      visGroups(groupname = "Promoter", size = 45, shape = "dot",color = list(background = "#33C1FF", border = NULL, highlight = "#33C1FF")) %>%
      visPhysics(solver = "forceAtlas2Based", stabilization = TRUE) %>%
      visOptions(nodesIdSelection = TRUE, highlightNearest = TRUE)
  })
  
  # C. Combined Aligned Plots
  output$combined_expr_plots <- renderPlot({
    net_data <- get_subnetwork()
    
    # Mapping logic for 10 clusters -> 3 stages
    cluster_mapping <- cluster_info %>%
      dplyr::select(cluster1) %>%
      dplyr::mutate(
        cluster1 = as.character(cluster1),
        stage = case_when(
          cluster1 %in% c("iPSC_0","iPSC_1" ) ~ "iPSC",
          cluster1 %in% c("NSC_0","NSC_1","NSC_2","NSC_3") ~ "NSC",
          TRUE ~ "Neuron"
        )
      )
    
    # 1. Chromatin Tile Plot (NOW AT TOP)
    gen_tile_plot <- function() {
      ids_meta <- net_data$nodes %>% 
        dplyr::filter(group %in% c("Enhancer", "Promoter")) %>% 
        dplyr::select(id, display_name) 
      
      if(nrow(ids_meta) == 0) return(ggplot() + theme_void() + labs(subtitle = "Chromatin State"))
      
      selected_node <- input$network_plot_selected
      
      t_data <- chromatin_data %>% 
        dplyr::filter(id %in% ids_meta$id) %>%
        left_join(ids_meta, by = "id") %>%
        left_join(cluster_mapping, by = c("timepoint" = "stage"), relationship = "many-to-many") %>%
        dplyr::mutate(is_selected = id %in% selected_node)
      
      state_colors <- c("Active" = "#E64B35FF", "Primed" = "#00A087FF", "CTCF" = "grey95",
                        "Repressed" = "#4DBBD5FF", "Bivalent" = "#4DBBD5FF", "Null" = "grey95")
      
      t_data$cluster1 <- factor(t_data$cluster1, levels=c("iPSC_0","iPSC_1","NSC_0", "NSC_1", "NSC_2", "NSC_3", "Neuron_0", "Neuron_1", "Neuron_2","Neuron_3"))
      
      ggplot(t_data, aes(x = cluster1, y = display_name, fill = state, alpha = is_selected)) +
        geom_tile(color = NA, linewidth = 0) +
        scale_fill_manual(values = state_colors) +
        scale_x_discrete(expand = c(0,0)) +
        scale_alpha_manual(values = c("TRUE" = 1.0, "FALSE" = 0.4), guide = "none") +
        theme_minimal(base_size = 12) +
        labs(subtitle = "Chromatin State", x = NULL, y = NULL, fill = "State") +
        theme(axis.text.x = element_blank(), panel.grid = element_blank(), legend.position = "bottom")
    }
    
    # 2. Expression Line Plots
    gen_line_plot <- function(grp, show_x = FALSE) {
      ids_meta <- net_data$nodes %>% dplyr::filter(group == grp) %>% dplyr::select(id, display_name)
      if(nrow(ids_meta) == 0) return(ggplot() + theme_void() + labs(subtitle = grp))
      
      pretty_title <- case_when(
        grp == "TF" ~ "TF (expression)",
        grp == "Enhancer" ~ "Enhancer (ATAC-signal)",
        grp == "Promoter" ~ "Promoter (TSS-signal)",
        TRUE ~ grp)
      
      selected_node <- input$network_plot_selected
      
      p_data <- expression_data %>% 
        dplyr::filter(id %in% ids_meta$id) %>%
        left_join(ids_meta, by = "id") %>%
        dplyr::mutate(value = log1p(value)) %>%
        dplyr::mutate(is_selected = id %in% selected_node)
      
      ggplot(p_data, aes(x = cluster1, y = value)) +
        # Visual cues for stages
        annotate("rect", xmin = 0.5, xmax = 2.5, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.3) +
        annotate("rect", xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf, fill = "grey95", alpha = 0.3) +
        geom_line(aes(color = display_name, group = id, linewidth = is_selected, alpha = is_selected)) + 
        geom_point(aes(color = display_name, size = is_selected)) +
        theme_minimal(base_size = 12) +
        scale_linewidth_manual(values = c("TRUE" = 2, "FALSE" = 0.6), guide = "none") +
        scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
        scale_size_manual(values = c("TRUE" = 4, "FALSE" = 1), guide = "none") +
        scale_x_discrete(breaks = cluster_info$cluster1, labels = cluster_info$label, expand = c(0,0)) +
        labs(subtitle = pretty_title, x = if(show_x) "Cell Clusters" else NULL, y = "log(Normalized Count + 1)", color = "ID") +
        theme(legend.position = "none", 
              axis.text.x = if(show_x) element_text(angle=90, hjust=1, color="black") else element_blank())
    }
    
    # Assemble: Tile (Top) -> TF -> Enh -> Prom (Bottom)
    p_tile <- gen_tile_plot()
    p_tf   <- gen_line_plot("TF", show_x = FALSE)
    p_enh  <- gen_line_plot("Enhancer", show_x = FALSE)
    p_prom <- gen_line_plot("Promoter", show_x = TRUE)
    
    (p_tile / p_tf / p_enh / p_prom) + 
      plot_layout(heights = c(1.2, 1, 1, 1))
  })
  
  # D. Table
  output$edge_table <- renderTable({
    net_data <- get_subnetwork()
    net_data$edges %>% dplyr::select(from, from_name, to, to_name, connection_type, estimate, to_note)
  })
  
  output$downloadData <- downloadHandler(
    filename = function() { paste0(input$search_id, "_network.csv") },
    content = function(file) { write.csv(get_subnetwork()$edges, file, row.names = FALSE) }
  )
}

shinyApp(ui, server)
