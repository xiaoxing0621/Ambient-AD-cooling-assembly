
# ==========================================================
# 运行网络分析
# ==========================================================

#定义函数
build_and_plot_network <- function(similarity_matrix, 
                                   p_adj_matrix = NULL,  # 添加p值矩阵参数，默认NULL
                                   asv_taxonomy_data,  
                                   functional_data = NULL,  
                                   tax_level = "Genus",
                                   R_cutoff = 0.82, 
                                   title = "",
                                   show_top_modules = 5,
                                   function_colors = NULL,
                                   show_node_labels = FALSE,
                                   n_random_networks = 1000) {
  
  # 1. 准备ASV名称和分类标签（使用命名向量）
  asv_names <- rownames(similarity_matrix)
  
  # 提取分类标签并创建命名向量
  if(tax_level == "Phylum") {
    tax_labels <- asv_taxonomy_data[match(asv_names, asv_taxonomy_data$Id), "Phylum"]
  } else if(tax_level == "Class") {
    tax_labels <- asv_taxonomy_data[match(asv_names, asv_taxonomy_data$Id), "Class"]
  } else if(tax_level == "Order") {
    tax_labels <- asv_taxonomy_data[match(asv_names, asv_taxonomy_data$Id), "Order"]
  } else if(tax_level == "Family") {
    tax_labels <- asv_taxonomy_data[match(asv_names, asv_taxonomy_data$Id), "Family"]
  } else if(tax_level == "Genus") {
    tax_labels <- asv_taxonomy_data[match(asv_names, asv_taxonomy_data$Id), "Genus"]
  } else {
    stop("tax_level必须是: 'Phylum', 'Class', 'Order', 'Family', 或 'Genus'")
  }
  
  # 清理标签并创建命名向量
  tax_labels <- gsub("^[^_]+__", "", tax_labels)
  tax_labels <- ifelse(tax_labels == "" | is.na(tax_labels), "Unclassified", tax_labels)
  names(tax_labels) <- asv_names  # 关键：创建命名向量
  
  # 2. 准备功能标签（如果提供）
  if(!is.null(functional_data)) {
    if(!all(c("Id", "Function") %in% colnames(functional_data))) {
      stop("functional_data必须包含'Id'和'Function'列")
    }
    
    # 创建功能标签命名向量
    function_labels <- setNames(functional_data$Function, functional_data$Id)
    
    # 填充缺失的功能标签
    missing_in_functional <- setdiff(asv_names, names(function_labels))
    if(length(missing_in_functional) > 0) {
      warning(sprintf("%d个ASV在功能数据中不存在，标记为'Others'", length(missing_in_functional)))
      function_labels[missing_in_functional] <- "Others"
    }
    
    # 确保所有ASV都有功能标签
    function_labels <- function_labels[asv_names]
    function_labels <- ifelse(is.na(function_labels) | function_labels == "", 
                              "Others", function_labels)
  } else {
    function_labels <- setNames(rep("No_function_data", length(asv_names)), asv_names)
  }
  
  # 3. 统计正负相关性比例（在过滤之前）
  cat("\n=== 相关性分析 ===\n")
  
  # 获取上三角矩阵的相关性值
  upper_tri <- similarity_matrix[upper.tri(similarity_matrix)]
  total_pairs <- length(upper_tri)
  
  # 统计不同阈值下的相关性
  positive_edges <- sum(upper_tri > R_cutoff)
  negative_edges <- sum(upper_tri < -R_cutoff)
  weak_edges <- total_pairs - positive_edges - negative_edges
  
  cat(sprintf("总边数: %d\n", total_pairs))
  cat(sprintf("正相关边数 (R > %.2f): %d (%.1f%%)\n", 
              R_cutoff, positive_edges, positive_edges/total_pairs*100))
  cat(sprintf("负相关边数 (R < -%.2f): %d (%.1f%%)\n", 
              R_cutoff, negative_edges, negative_edges/total_pairs*100))
  cat(sprintf("弱相关边数: %d (%.1f%%)\n", 
              weak_edges, weak_edges/total_pairs*100))
  
  # 4. 分析负相关涉及的物种（分类）
  negative_analysis <- list()  # 先初始化空列表
  
  # 只有在有负相关边时才进行分析
  if(negative_edges > 0) {
    # 找出所有负相关的边
    negative_indices <- which(similarity_matrix < -R_cutoff & upper.tri(similarity_matrix), arr.ind = TRUE)
    
    if(nrow(negative_indices) > 0) {
      # 提取负相关边涉及的ASV
      negative_edges_df <- data.frame(
        ASV1 = rownames(similarity_matrix)[negative_indices[, 1]],
        ASV2 = rownames(similarity_matrix)[negative_indices[, 2]],
        correlation = similarity_matrix[negative_indices]
      )
      
      # 统计每个ASV参与的负相关边数量
      all_negative_asvs <- c(negative_edges_df$ASV1, negative_edges_df$ASV2)
      asv_negative_count <- table(all_negative_asvs)
      
      # 添加分类信息
      asv_negative_df <- data.frame(
        ASV = names(asv_negative_count),
        negative_edge_count = as.numeric(asv_negative_count),
        tax_label = tax_labels[names(asv_negative_count)]
      ) %>%
        arrange(desc(negative_edge_count))
      
      # 按分类统计
      tax_negative_summary <- asv_negative_df %>%
        group_by(tax_label) %>%
        summarise(
          n_asvs = n(),
          total_negative_edges = sum(negative_edge_count),
          avg_negative_per_asv = mean(negative_edge_count)
        ) %>%
        arrange(desc(total_negative_edges))
      
      cat("\n=== 负相关分析 ===\n")
      cat(sprintf("涉及负相关的ASV总数: %d\n", nrow(asv_negative_df)))
      cat(sprintf("涉及负相关的分类群数: %d\n", nrow(tax_negative_summary)))
      
      # 创建负相关物种分布条形图（数据量少时用条形图更合适）
      if(nrow(tax_negative_summary) > 0) {
        p_negative_tax <- ggplot(tax_negative_summary, 
                                 aes(x = reorder(tax_label, -total_negative_edges), 
                                     y = total_negative_edges)) +
          geom_bar(stat = "identity", fill = "#c1c1c1") +
          labs(subtitle = paste("R < -", R_cutoff, sep = ""),
               x = tax_level,
               y = "Number of Negative Correlation"
          ) +
          theme_bw() +
          theme(
            plot.title = element_text(hjust = 0.5, size = 12),
            plot.subtitle = element_text(hjust = 0.5, size = 10),
            axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none"
          ) +
          geom_text(aes(label = total_negative_edges), 
                    vjust = -0.5, size = 3)
      } else {
        p_negative_tax <- NULL
      }
      
      # 保存负相关分析结果
      negative_analysis <- list(
        negative_edges_df = negative_edges_df,
        asv_negative_df = asv_negative_df,
        tax_negative_summary = tax_negative_summary,
        negative_tax_plot = p_negative_tax
      )
    }
  } else {
    cat("\n=== 负相关分析 ===\n")
    cat("没有发现显著的负相关边\n")
    negative_analysis <- list(
      negative_edges_df = NULL,
      asv_negative_df = NULL,
      tax_negative_summary = NULL,
      negative_tax_plot = NULL
    )
  }
  
  # 5. 构建网络 - 同时考虑相关性和p值
  similarity_matrix <- ifelse(similarity_matrix > R_cutoff, similarity_matrix, 0)
  
  diag(similarity_matrix) <- 0
  
  graph <- graph_from_adjacency_matrix(
    similarity_matrix, 
    mode = "undirected", 
    weighted = TRUE, 
    diag = FALSE
  )
  
  # 移除孤立节点
  graph <- igraph::delete_vertices(graph, which(igraph::degree(graph) == 0))
  
  if (vcount(graph) == 0) {
    stop("没有节点满足筛选条件，请降低R_cutoff值")
  }
  
  # 计算一次布局，保存坐标到节点属性中
  layout_fr <- layout_with_fr(graph)
  V(graph)$layout_x <- layout_fr[, 1]
  V(graph)$layout_y <- layout_fr[, 2]
  
  # 6. 添加节点属性（使用命名向量确保准确匹配）
  remaining_asvs <- V(graph)$name
  
  # 使用命名向量直接按名称提取
  V(graph)$tax_label <- tax_labels[remaining_asvs]
  
  # 功能标签处理：创建显示标签（将Fermentation显示为fermenter）
  if(!is.null(functional_data)) {
    # 创建功能标签命名向量
    display_function_labels <- function_labels[remaining_asvs]
    # 将Fermentation替换为fermenter
    display_function_labels <- ifelse(display_function_labels == "Fermentation", 
                                      "Fermenter", display_function_labels)
    V(graph)$function_label <- display_function_labels
  } else {
    V(graph)$function_label <- rep("No_function_data", length(remaining_asvs))
  }
  
  # 检查匹配结果
  cat("\n=== 标签匹配检查 ===\n")
  cat(sprintf("总节点数: %d\n", vcount(graph)))
  cat(sprintf("成功匹配分类标签: %d\n", sum(!is.na(V(graph)$tax_label))))
  cat(sprintf("缺失分类标签: %d\n", sum(is.na(V(graph)$tax_label))))
  
  # 填充缺失值
  if(any(is.na(V(graph)$tax_label))) {
    V(graph)$tax_label[is.na(V(graph)$tax_label)] <- "Unclassified"
  }
  
  if(any(is.na(V(graph)$function_label))) {
    V(graph)$function_label[is.na(V(graph)$function_label)] <- "Others"
  }
  
  # 计算节点度
  V(graph)$degree <- as.numeric(igraph::degree(graph))
  
  # 社区检测（模块化）- 使用walktrap算法
  communities <- cluster_walktrap(graph)
  V(graph)$module <- as.character(membership(communities))
  
  # 计算模块大小并排序
  module_sizes <- table(V(graph)$module)
  module_sizes_sorted <- sort(module_sizes, decreasing = TRUE)
  
  # 只保留前N个模块，其余标记为"Other"
  top_modules <- names(module_sizes_sorted)[1:min(show_top_modules, length(module_sizes_sorted))]
  V(graph)$module_top <- ifelse(V(graph)$module %in% top_modules, 
                                V(graph)$module, 
                                "Other")
  
  # 7. 创建自定义颜色映射
  unique_taxa <- unique(V(graph)$tax_label)
  n_colors <- length(unique_taxa)
  
  set3_colors <- brewer.pal(min(12, n_colors), "Set3")
  
  if(n_colors > 12) {
    color_palette <- colorRampPalette(set3_colors)(n_colors)
  } else {
    color_palette <- set3_colors[1:n_colors]
  }
  
  names(color_palette) <- unique_taxa
  
  # 8. 为模块分配颜色
  unique_modules <- unique(V(graph)$module_top)
  n_modules <- length(unique_modules)
  
  # 使用Set1调色板，为"Other"模块使用灰色
  module_colors <- brewer.pal(min(9, n_modules), "Set1")
  if(n_modules > 9) {
    module_colors <- colorRampPalette(module_colors)(n_modules)
  }
  
  # 确保"Other"模块使用灰色
  names(module_colors) <- unique_modules
  if("Other" %in% unique_modules) {
    module_colors["Other"] <- "#c1c1c1"  # 灰色
  }
  
  # 9. 创建边属性
  E(graph)$weight <- E(graph)$weight
  E(graph)$linesize <- E(graph)$weight
  
  # 10. 转换为tbl_graph
  graph_tidy <- as_tbl_graph(graph) %>%
    activate(nodes) %>%
    mutate(
      tax_label = V(graph)$tax_label,
      function_label = V(graph)$function_label,
      degree = V(graph)$degree,
      module = V(graph)$module,
      module_top = V(graph)$module_top
    )
  
  # 11. 创建vertices数据框
  vertices <- data.frame(
    name = V(graph)$name,
    degree = V(graph)$degree,
    module = V(graph)$module,
    module_top = V(graph)$module_top,
    tax_label = V(graph)$tax_label,
    function_label = V(graph)$function_label,
    stringsAsFactors = FALSE
  )
  
  # 添加详细的调试信息
  cat("\n=== 模块调试信息 ===\n")
  cat("原始模块数量:", length(unique(V(graph)$module)), "\n")
  cat("原始模块大小排序:\n")
  print(sort(table(V(graph)$module), decreasing = TRUE))
  
  cat("\n模块大小排序（table输出）:\n")
  print(module_sizes_sorted)
  
  cat("\n前", show_top_modules, "个模块:", paste(top_modules, collapse = ", "), "\n")
  
  cat("\nmodule_top分布:\n")
  print(table(V(graph)$module_top))
  
  cat("\nvertices中module_top分布:\n")
  print(table(vertices$module_top))
  
  # 显示前几个节点的module和module_top
  cat("\n前10个节点的module和module_top:\n")
  head_vertices <- head(vertices, 10)
  for(i in 1:nrow(head_vertices)) {
    cat(sprintf("  %s: module=%s, module_top=%s\n", 
                head_vertices$name[i], 
                head_vertices$module[i],
                head_vertices$module_top[i]))
  }
  
  # 检查是否有重复的module编号
  cat("\n模块编号检查:\n")
  cat("module值是否都是唯一的?", length(unique(vertices$module)) == nrow(vertices), "\n")
  cat("module_top值是否都是唯一的?", length(unique(vertices$module_top)) == nrow(vertices), "\n")
  
  # 12. 初始化module_function_pies
  module_function_pies <- list(data = NULL, plots = NULL)
  
  # 13. 计算模块功能组成（如果提供了功能数据）
  if(!is.null(functional_data)) {
    generate_module_function_pies <- function(vertices, top_n = show_top_modules, function_colors = NULL) {
      
      # 创建数据的本地副本，避免修改原数据
      local_vertices <- vertices
      
      # 过滤出前N个模块（排除"Other"）
      top_modules_summary <- local_vertices %>%
        filter(module_top != "Other") %>%
        group_by(module_top) %>%
        summarise(n = n(), .groups = "drop") %>%
        arrange(desc(n))
      
      # 如果没有有效模块
      if(nrow(top_modules_summary) == 0) {
        cat("\n没有找到有效模块（除了'Other'）\n")
        return(list(data = NULL, plots = NULL))
      }
      
      # 取前N个
      top_modules_data <- top_modules_summary %>%
        slice_head(n = min(top_n, nrow(top_modules_summary))) %>%
        pull(module_top)
      
      cat("\n=== 模块功能组成分析 ===\n")
      cat("将分析以下模块:", paste(top_modules_data, collapse = ", "), "\n\n")
      
      pie_data_list <- list()
      pie_plots <- list()
      
      for(module_id in top_modules_data) {
        # 获取该模块的节点
        module_nodes <- local_vertices %>%
          filter(module_top == module_id)
        
        cat(sprintf("模块 %s: %d个节点\n", module_id, nrow(module_nodes)))
        
        # 计算功能组成
        module_data <- module_nodes %>%
          group_by(function_label) %>%
          summarise(count = n(), .groups = "drop") %>%
          mutate(
            proportion = count / sum(count) * 100,
            module = module_id
          ) %>%
          arrange(desc(count))
        
        # 保存数据
        pie_data_list[[as.character(module_id)]] <- module_data
        
        # 创建饼图
        if(nrow(module_data) > 0) {
          # 准备标签位置
          module_data <- module_data %>%
            arrange(desc(function_label)) %>%
            mutate(
              ypos = cumsum(proportion) - 0.5 * proportion
            )
          
          # 创建饼图
          p <- ggplot(module_data, aes(x = "", y = proportion, fill = function_label)) +
            geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.5) +
            coord_polar("y", start = 0) +
            scale_fill_brewer(palette = "Set3") +
            labs(
              title = paste("Module", module_id),
              subtitle = paste("Total:", nrow(module_nodes), "nodes"),
              fill = "Function"
            ) +
            theme_void() +
            theme(
              plot.title = element_text(hjust = 0.5, size = 11),
              plot.subtitle = element_text(hjust = 0.5, size = 10),
              legend.position = "right",
              legend.text = element_text(size = 8)
            )
          
          if(!is.null(function_colors)) {
            # 将颜色映射键从Fermentation改为fermenter
            adjusted_function_colors <- function_colors
            names(adjusted_function_colors) <- ifelse(names(adjusted_function_colors) == "Fermentation", 
                                                      "Fermenter", names(adjusted_function_colors))
            
            # 使用调整后的颜色
            fill_colors <- adjusted_function_colors[unique(module_data$function_label)]
            
            # 处理缺失颜色
            if(any(is.na(fill_colors))) {
              missing_colors <- which(is.na(fill_colors))
              n_missing <- length(missing_colors)
              if(n_missing > 0) {
                default_colors <- brewer.pal(max(3, n_missing), "Set2")[1:n_missing]
                names(default_colors) <- names(fill_colors)[missing_colors]
                fill_colors[missing_colors] <- default_colors
              }
            }
            
            p <- p + scale_fill_manual(values = fill_colors)
          } else {
            # 用默认颜色
            p <- p + scale_fill_brewer(palette = "Set3")
          }
          
          # 添加标签
          if(nrow(module_data) <= 8) {
            
            # 重新计算标签位置，确保与饼图数据顺序一致
            label_data <- module_data %>%
              arrange(desc(function_label)) %>%
              mutate(
                ypos = cumsum(proportion) - 0.5 * proportion
              )
            p <- p +
              geom_text(aes(y = ypos, 
                            label = ifelse(proportion > 5, 
                                           paste0(round(proportion, 1), "%"), 
                                           "")), 
                        color = "black", size = 3)
          }
          
          pie_plots[[as.character(module_id)]] <- p
        }
      }
      
      # 合并所有数据
      if(length(pie_data_list) > 0) {
        summary_table <- bind_rows(pie_data_list, .id = "module") %>%
          select(module, function_label, count, proportion) %>%
          arrange(module, desc(proportion))
        
        # 打印摘要
        cat("\n=== 功能组成摘要 ===\n")
        for(module_id in names(pie_data_list)) {
          module_data <- pie_data_list[[module_id]]
          total_nodes <- sum(module_data$count)
          
          cat(sprintf("\nModule %s (%d nodes):\n", module_id, total_nodes))
          for(i in 1:min(5, nrow(module_data))) {
            cat(sprintf("  %s: %d (%.1f%%)\n", 
                        module_data$function_label[i],
                        module_data$count[i],
                        module_data$proportion[i]))
          }
        }
      } else {
        summary_table <- data.frame(module = character(),
                                    function_label = character(),
                                    count = numeric(),
                                    proportion = numeric())
      }
      
      return(list(
        data = summary_table,
        plots = pie_plots
      ))
    }
    
    # 生成模块功能组成分析
    module_function_pies <- generate_module_function_pies(
      vertices = vertices, 
      top_n = show_top_modules,
      function_colors = function_colors  # 传递颜色
    )
    
  } else {
    cat("\n未提供功能数据，跳过模块功能组成分析\n")
    # 已经初始化了module_function_pies为NULL
  }
  
  # 14. 计算网络拓扑属性
  network_properties <- list(
    num_nodes = vcount(graph),
    num_edges = ecount(graph),
    density = edge_density(graph),
    avg_degree = mean(igraph::degree(graph)),
    avg_path_length = mean_distance(graph, directed = FALSE, unconnected = TRUE),
    diameter = diameter(graph),
    transitivity = transitivity(graph),
    modularity = modularity(communities)
  )
  
  cat("\n=== 网络拓扑属性 ===\n")
  cat(sprintf("节点数: %d\n", network_properties$num_nodes))
  cat(sprintf("边数: %d\n", network_properties$num_edges))
  cat(sprintf("图密度: %.4f\n", network_properties$density))
  cat(sprintf("平均度: %.2f\n", network_properties$avg_degree))
  cat(sprintf("平均路径长度: %.3f\n", network_properties$avg_path_length))
  cat(sprintf("网络直径: %.1f\n", network_properties$diameter))
  cat(sprintf("传递性: %.4f\n", network_properties$transitivity))
  cat(sprintf("模块化: %.4f\n", network_properties$modularity))
  
  # 15. 生成随机网络计算小世界属性
  cat("\n=== 生成随机网络 ===\n")
  cat(sprintf("生成 %d 个随机网络...\n", n_random_networks))
  
  generate_random_networks_func <- function(n, e, nReps = n_random_networks) {
    results <- matrix(NA, nrow = nReps, ncol = 6)
    colnames(results) <- c("cc", "apl", "md", "gd", "nd", "ad")
    
    if(interactive()) {
      pb <- txtProgressBar(min = 0, max = nReps, style = 3)
    }
    
    for (j in 1:nReps) {
      # 生成随机网络
      g <- sample_gnm(n = n, m = e)
      
      # 计算拓扑特征
      c <- cluster_walktrap(g)
      md <- modularity(g, as.numeric(membership(c))) 
      cc <- transitivity(g, type = "global")
      apl <- mean_distance(g, directed = FALSE, unconnected = TRUE)
      gd <- edge_density(g, loops = FALSE)
      nd <- diameter(g, directed = FALSE, unconnected = TRUE)
      ad <- mean(igraph::degree(g))
      
      # 存储结果
      results[j, ] <- c(cc, apl, md, gd, nd, ad)
      
      if(interactive() && j %% 100 == 0) {
        setTxtProgressBar(pb, j)
      }
    }
    
    if(interactive()) {
      setTxtProgressBar(pb, nReps)
      close(pb)
    }
    
    # 计算平均值和标准差
    avg_metrics <- colMeans(results)
    sd_metrics <- apply(results, 2, sd)
    
    cat("随机网络统计完成\n")
    
    return(list(
      mean = avg_metrics,
      sd = sd_metrics,
      all_results = results
    ))
  }
  
  random_network_stats <- generate_random_networks_func(
    n = network_properties$num_nodes,
    e = network_properties$num_edges,
    nReps = n_random_networks
  )
  
  # 16. 计算小世界属性
  calculate_small_world <- function(real_cc, real_apl, random_stats) {
    # 计算σ值
    sigma <- (real_cc / random_stats$mean["cc"]) / (real_apl / random_stats$mean["apl"])
    
    result_df <- data.frame(
      属性 = c("Obs_cc", "Obs_apl",
             "Rand_cc", "Rand_apl",
             "σ"),
      值 = c(round(real_cc, 4), round(real_apl, 4),
            round(random_stats$mean["cc"], 4), 
            round(random_stats$mean["apl"], 4),
            round(sigma, 4))
    )
    
    cat("\n=== 小世界属性 ===\n")
    print(result_df)
    cat("\n随机网络统计 (mean ± SD):\n")
    cat(sprintf("聚类系数: %.4f ± %.4f\n", 
                random_stats$mean["cc"], random_stats$sd["cc"]))
    cat(sprintf("平均路径长度: %.4f ± %.4f\n", 
                random_stats$mean["apl"], random_stats$sd["apl"]))
    cat(sprintf("模块化: %.4f ± %.4f\n", 
                random_stats$mean["md"], random_stats$sd["md"]))
    cat(sprintf("图密度: %.4f ± %.4f\n", 
                random_stats$mean["gd"], random_stats$sd["gd"]))
    cat(sprintf("网络直径: %.1f ± %.1f\n", 
                random_stats$mean["nd"], random_stats$sd["nd"]))
    cat(sprintf("平均度: %.2f ± %.2f\n", 
                random_stats$mean["ad"], random_stats$sd["ad"]))
    
    return(result_df)
  }
  
  small_world_props <- calculate_small_world(
    real_cc = network_properties$transitivity,
    real_apl = network_properties$avg_path_length,
    random_stats = random_network_stats
  )
  
  # 17. 绘图函数
  plot_network <- function(coloring = "taxonomy") {  
    
    if(coloring == "taxonomy") {
      fill_var <- "tax_label"
      fill_title <- tax_level
      fill_colors <- color_palette
    } else if(coloring == "function") {
      fill_var <- "function_label"
      fill_title <- "Function"
      
      # 为功能创建颜色映射
      unique_funcs <- unique(vertices$function_label)
      
      # 使用自定义颜色或生成颜色
      if(!is.null(function_colors)) {
        # 将颜色映射键从Fermentation改为fermenter
        adjusted_function_colors <- function_colors
        names(adjusted_function_colors) <- ifelse(names(adjusted_function_colors) == "Fermentation", 
                                                  "Fermenter", names(adjusted_function_colors))
        
        # 直接按unique_funcs的顺序提取颜色
        fill_colors <- adjusted_function_colors[unique_funcs]
        
        # 如果有缺失的颜色，用默认颜色补充
        if(any(is.na(fill_colors))) {
          missing_funcs <- unique_funcs[is.na(fill_colors)]
          # 为缺失的功能生成颜色
          n_missing <- length(missing_funcs)
          if(n_missing > 0) {
            default_colors <- brewer.pal(max(3, n_missing), "Set2")[1:n_missing]
            names(default_colors) <- missing_funcs
            fill_colors[is.na(fill_colors)] <- default_colors
          }
        }
      } else {
        # 自动生成颜色
        n_funcs <- length(unique_funcs)
        
        if(n_funcs <= 8) {
          func_colors <- brewer.pal(max(3, n_funcs), "Set2")[1:n_funcs]
        } else if(n_funcs <= 12) {
          func_colors <- brewer.pal(n_funcs, "Set3")
        } else {
          func_colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_funcs)
        }
        names(func_colors) <- unique_funcs
        fill_colors <- func_colors
      }
      
    } else if(coloring == "module") {
      fill_var <- "module_top"
      fill_title <- "Module"
      fill_colors <- module_colors
    } else {
      stop("coloring必须是'taxonomy', 'function', 或'module'")
    }
    
    # 简单直接：创建图形 - 使用固定布局
    p <- ggraph(graph_tidy, layout = "manual", 
                x = V(graph)$layout_x, 
                y = V(graph)$layout_y) + 
      geom_edge_link(
        aes(edge_color = linesize),  # 用颜色表示相关性
        edge_width = 1  # 固定边宽
      ) +
      
      # 热图风格的渐变色条
      scale_edge_colour_gradientn(
        colors = c("#F4B5BD","#F7949A","#FB7478","#FD4F52","#FE2729"),
        limits = c(0.82, 1.00), 
        name = "Correlation"  # 简单设置名称
      ) +
      
      # 节点设置
      geom_node_point(
        aes(
          size = degree, 
          fill = !!sym(fill_var)
        ), 
        shape = 21, 
        color = 'black', 
        alpha = 0.9
      ) +
      
      # 节点大小比例尺
      scale_size(
        range = c(2, 10),
        name = "Degree"
      ) +
      
      # 填充颜色比例尺
      scale_fill_manual(
        values = fill_colors,
        name = fill_title
      ) +
      labs(title = title) +
      theme_bw() +
      theme(
        panel.grid = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        legend.position = "right"
      )
    
    # 只有在show_node_labels为TRUE时才添加文本标签
    if(show_node_labels) {
      p <- p + 
        geom_node_text(
          aes(label = ifelse(
            degree > quantile(degree, 0.75),
            if(coloring == "taxonomy") {
              sapply(as.character(tax_label), function(x) {
                if(nchar(x) > 20) paste0(substr(x, 1, 17), "...") else x
              })
            } else if(coloring == "function") {
              sapply(as.character(function_label), function(x) {
                if(nchar(x) > 25) paste0(substr(x, 1, 22), "...") else x
              })
            } else {
              as.character(module_top)
            },
            ""
          )), 
          size = 3, 
          color = "black",
          repel = TRUE
        )
    }
    
    return(p)
  }
  
  # 18. 创建三个图
  p_tax <- plot_network(coloring = "taxonomy")
  p_func <- if(!is.null(functional_data)) plot_network(coloring = "function") else NULL
  p_module <- plot_network(coloring = "module")
  
  # 19. 保存GML文件
  save_gml_file <- function(graph, filename = "network.gml") {
    # 添加节点属性
    V(graph)$tax_label <- vertices$tax_label[match(V(graph)$name, vertices$name)]
    V(graph)$function_label <- vertices$function_label[match(V(graph)$name, vertices$name)]
    V(graph)$degree <- vertices$degree[match(V(graph)$name, vertices$name)]
    V(graph)$module <- vertices$module[match(V(graph)$name, vertices$name)]
    V(graph)$module_top <- vertices$module_top[match(V(graph)$name, vertices$name)]
    
    # 添加边属性
    E(graph)$correlation <- E(graph)$weight
    
    # 保存为GML文件
    write_graph(graph, filename, format = "gml")
    cat(sprintf("\n已保存网络为GML文件: %s\n", filename))
  }
  
  # 自动保存GML文件
  gml_filename <- paste0("network_", title, ".gml")
  save_gml_file(graph, filename = gml_filename)
  
  # 20. 返回结果
  return(list(
    plot_tax = p_tax,
    plot_function = p_func,
    plot_module = p_module,
    negative_tax_plot = negative_analysis$negative_tax_plot,
    module_function_pies = module_function_pies,  # 现在总是有定义
    vertices = vertices,
    graph = graph,
    network_properties = network_properties,
    correlation_stats = list(
      total_pairs = total_pairs,
      positive_edges = positive_edges,
      negative_edges = negative_edges,
      weak_edges = weak_edges
    ),
    negative_analysis = negative_analysis,
    random_network_stats = random_network_stats,
    small_world_props = small_world_props,
    gml_filename = gml_filename
  ))
}


