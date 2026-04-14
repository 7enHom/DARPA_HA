/*******************************************************************************
 * Software License Agreement (BSD License)
 *
 * Copyright (c) 2022 Zhang Zhimeng
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without modification,
 * are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
 * EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
 * OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
 * SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 * INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
 * TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
 * BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY
 * WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 ******************************************************************************/

#include "hybrid_a_star/hybrid_a_star_flow.h"

#include <nav_msgs/Path.h>
#include <std_msgs/ColorRGBA.h>
#include <visualization_msgs/Marker.h>
#include <visualization_msgs/MarkerArray.h>
#include <tf/transform_datatypes.h>
#include <tf/transform_broadcaster.h>

__attribute__((unused)) double Mod2Pi(const double &x) {
    double v = fmod(x, 2 * M_PI);

    if (v < -M_PI) {
        v += 2.0 * M_PI;
    } else if (v > M_PI) {
        v -= 2.0 * M_PI;
    }

    return v;
}

HybridAStarFlow::HybridAStarFlow(ros::NodeHandle &nh) {
    double steering_angle = nh.param("planner/steering_angle", 10);
    int steering_angle_discrete_num = nh.param("planner/steering_angle_discrete_num", 1);
    double wheel_base = nh.param("planner/wheel_base", 1.0);
    double segment_length = nh.param("planner/segment_length", 1.6);
    int segment_length_discrete_num = nh.param("planner/segment_length_discrete_num", 8);
    double steering_penalty = nh.param("planner/steering_penalty", 1.05);
    double steering_change_penalty = nh.param("planner/steering_change_penalty", 1.5);
    double reversing_penalty = nh.param("planner/reversing_penalty", 2.0);
    double shot_distance = nh.param("planner/shot_distance", 5.0);

    kinodynamic_astar_searcher_ptr_ = std::make_shared<HybridAStar>(
            steering_angle, steering_angle_discrete_num, segment_length, segment_length_discrete_num, wheel_base,
            steering_penalty, reversing_penalty, steering_change_penalty, shot_distance
    );
    costmap_sub_ptr_ = std::make_shared<CostMapSubscriber>(nh, "/map", 1);
    init_pose_sub_ptr_ = std::make_shared<InitPoseSubscriber2D>(nh, "/initialpose", 1);
    goal_pose_sub_ptr_ = std::make_shared<GoalPoseSubscriber2D>(nh, "/move_base_simple/goal", 1);

    path_pub_ = nh.advertise<nav_msgs::Path>("searched_path", 1);
    searched_tree_pub_ = nh.advertise<visualization_msgs::Marker>("searched_tree", 1);
    vehicle_path_pub_ = nh.advertise<visualization_msgs::MarkerArray>("vehicle_path", 1);

    has_map_ = false;
    segment_length_ = segment_length;
    segment_length_discrete_num_ = segment_length_discrete_num;
}

void HybridAStarFlow::Run() {
    ReadData();

    if (!has_map_) {
        if (costmap_deque_.empty()) {
            return;
        }

        current_costmap_ptr_ = costmap_deque_.front();
        costmap_deque_.pop_front();

        const double map_resolution = static_cast<float>(current_costmap_ptr_->info.resolution);
        // state_grid_resolution 必须与 segment_length 保持一致。
        // 状态栅格用于对连续状态去重：落在同一格子的节点只保留 f_cost 最低的一个。
        // 若 segment_length < state_grid_resolution（原来硬编码为 1.0），
        // 则直行一步可能仍落在当前格子内被剪枝，而转弯一步因方向偏移更容易落入相邻格子而存活，
        // 导致搜索器系统性地偏好转弯路径，产生蜿蜒轨迹。
        kinodynamic_astar_searcher_ptr_->Init(
                current_costmap_ptr_->info.origin.position.x,
                1.0 * current_costmap_ptr_->info.width * current_costmap_ptr_->info.resolution,
                current_costmap_ptr_->info.origin.position.y,
                1.0 * current_costmap_ptr_->info.height * current_costmap_ptr_->info.resolution,
                segment_length_, map_resolution
        );

        unsigned int map_w = std::floor(current_costmap_ptr_->info.width);
        unsigned int map_h = std::floor(current_costmap_ptr_->info.height);
        for (unsigned int w = 0; w < map_w; ++w) {
            for (unsigned int h = 0; h < map_h; ++h) {
                if (current_costmap_ptr_->data[h * current_costmap_ptr_->info.width + w]) {
                    kinodynamic_astar_searcher_ptr_->SetObstacle(w, h);
                }
            }
        }
        has_map_ = true;
    }
    costmap_deque_.clear();

    // 用最新起点更新缓存，有新数据则标记需要重规划
    if (HasStartPose()) {
        current_init_pose_ptr_ = init_pose_deque_.back();
        init_pose_deque_.clear();
        has_start_ = true;
        need_replan_ = true;
    }

    // 用最新终点更新缓存，有新数据则标记需要重规划
    if (HasGoalPose()) {
        current_goal_pose_ptr_ = goal_pose_deque_.back();
        goal_pose_deque_.clear();
        has_goal_ = true;
        need_replan_ = true;
    }

    // 起点和终点都就绪，且有新数据时才执行规划
    if (has_start_ && has_goal_ && need_replan_) {
        need_replan_ = false;

        double start_yaw = tf::getYaw(current_init_pose_ptr_->pose.pose.orientation);
        double goal_yaw = tf::getYaw(current_goal_pose_ptr_->pose.orientation);

        Vec3d start_state = Vec3d(
                current_init_pose_ptr_->pose.pose.position.x,
                current_init_pose_ptr_->pose.pose.position.y,
                start_yaw
        );
        Vec3d goal_state = Vec3d(
                current_goal_pose_ptr_->pose.position.x,
                current_goal_pose_ptr_->pose.position.y,
                goal_yaw
        );

        if (kinodynamic_astar_searcher_ptr_->Search(start_state, goal_state)) {
            auto path = kinodynamic_astar_searcher_ptr_->GetPath();
            PublishPath(path);
            PublishVehiclePath(path, 0.8, 1.7, 5u);
            PublishSearchedTree(kinodynamic_astar_searcher_ptr_->GetSearchedTree());

            nav_msgs::Path path_ros;
            geometry_msgs::PoseStamped pose_stamped;

            for (const auto &pose: path) {
                pose_stamped.header.frame_id = "world";
                pose_stamped.pose.position.x = pose.x();
                pose_stamped.pose.position.y = pose.y();
                pose_stamped.pose.position.z = 0.0;

                pose_stamped.pose.orientation = tf::createQuaternionMsgFromRollPitchYaw(0, 0, pose.z());

                path_ros.poses.emplace_back(pose_stamped);
            }

            path_ros.header.frame_id = "world";
            path_ros.header.stamp = ros::Time::now();
            static tf::TransformBroadcaster transform_broadcaster;
            for (const auto &pose: path_ros.poses) {
                tf::Transform transform;
                transform.setOrigin(tf::Vector3(pose.pose.position.x, pose.pose.position.y, 0.0));

                tf::Quaternion q;
                q.setX(pose.pose.orientation.x);
                q.setY(pose.pose.orientation.y);
                q.setZ(pose.pose.orientation.z);
                q.setW(pose.pose.orientation.w);
                transform.setRotation(q);

                transform_broadcaster.sendTransform(tf::StampedTransform(transform,
                                                                         ros::Time::now(), "world",
                                                                         "ground_link")
                );

                ros::Duration(0.05).sleep();
            }
        }

        // debug
//        std::cout << "visited nodes: " << kinodynamic_astar_searcher_ptr_->GetVisitedNodesNumber() << std::endl;
        kinodynamic_astar_searcher_ptr_->Reset();
    }
}

void HybridAStarFlow::ReadData() {
    costmap_sub_ptr_->ParseData(costmap_deque_);
    init_pose_sub_ptr_->ParseData(init_pose_deque_);
    goal_pose_sub_ptr_->ParseData(goal_pose_deque_);
}

void HybridAStarFlow::InitPoseData() {
    current_init_pose_ptr_ = init_pose_deque_.front();
    init_pose_deque_.pop_front();

    current_goal_pose_ptr_ = goal_pose_deque_.front();
    goal_pose_deque_.pop_front();
}

bool HybridAStarFlow::HasGoalPose() {
    return !goal_pose_deque_.empty();
}

bool HybridAStarFlow::HasStartPose() {
    return !init_pose_deque_.empty();
}

void HybridAStarFlow::PublishPath(const VectorVec3d &path) {
    nav_msgs::Path nav_path;

    // 每隔 path_publish_step_ 个点发布一次，避免 RViz 箭头过密
    // path_publish_step_ = segment_length_discrete_num（即每个搜索节点取末尾一点）
    const unsigned int step = static_cast<unsigned int>(segment_length_discrete_num_);

    geometry_msgs::PoseStamped pose_stamped;
    for (unsigned int idx = 0; idx < path.size(); idx += step) {
        const auto &pose = path[idx];
        pose_stamped.header.frame_id = "world";
        pose_stamped.pose.position.x = pose.x();
        pose_stamped.pose.position.y = pose.y();
        pose_stamped.pose.position.z = 0.0;
        pose_stamped.pose.orientation = tf::createQuaternionMsgFromYaw(pose.z());

        nav_path.poses.emplace_back(pose_stamped);
    }
    // 确保终点一定被加入
    if (!path.empty() && (path.size() - 1) % step != 0) {
        const auto &last = path.back();
        pose_stamped.header.frame_id = "world";
        pose_stamped.pose.position.x = last.x();
        pose_stamped.pose.position.y = last.y();
        pose_stamped.pose.position.z = 0.0;
        pose_stamped.pose.orientation = tf::createQuaternionMsgFromYaw(last.z());
        nav_path.poses.emplace_back(pose_stamped);
    }

    nav_path.header.frame_id = "world";
    nav_path.header.stamp = timestamp_;

    path_pub_.publish(nav_path);
}

void HybridAStarFlow::PublishVehiclePath(const VectorVec3d &path, double width,
                                         double length, unsigned int vehicle_interval = 5u) {
    visualization_msgs::MarkerArray vehicle_array;

    // 先发一个 DELETE_ALL Marker 清除上一帧的所有旧 Marker
    visualization_msgs::Marker clear_marker;
    clear_marker.action = visualization_msgs::Marker::DELETEALL;
    vehicle_array.markers.emplace_back(clear_marker);

    // 收集要绘制的帧索引：常规间隔帧 + 末帧（若末帧不在常规间隔上则额外加入）
    std::vector<unsigned int> indices;
    for (unsigned int i = 0; i < path.size(); i += vehicle_interval)
        indices.push_back(i);
    if (!path.empty() && (path.size() - 1) % vehicle_interval != 0)
        indices.push_back(static_cast<unsigned int>(path.size() - 1));

    int marker_id = 0;
    const double rear_axle_to_center = length / 2.0 - 0.5;  // 0.5 = rear_axle_dist

    for (unsigned int idx = 0; idx < indices.size(); ++idx) {
        unsigned int i = indices[idx];
        const double yaw = path[i].z();
        const bool is_first = (i == 0);
        const bool is_last  = (i == static_cast<unsigned int>(path.size() - 1));

        // --- 车体矩形 ---
        visualization_msgs::Marker vehicle;
        vehicle.header.frame_id = "world";
        vehicle.header.stamp = ros::Time::now();
        vehicle.type = visualization_msgs::Marker::CUBE;
        vehicle.action = visualization_msgs::Marker::ADD;
        vehicle.id = marker_id++;
        vehicle.scale.x = length;  // 局部 x = 车长方向
        vehicle.scale.y = width;   // 局部 y = 车宽方向
        vehicle.scale.z = 0.01;
        vehicle.pose.position.x = path[i].x() + rear_axle_to_center * std::cos(yaw);
        vehicle.pose.position.y = path[i].y() + rear_axle_to_center * std::sin(yaw);
        vehicle.pose.position.z = 0.0;
        vehicle.pose.orientation = tf::createQuaternionMsgFromYaw(yaw);

        if (is_first) {
            vehicle.color = [](){ std_msgs::ColorRGBA c; c.r=0; c.g=1; c.b=0; c.a=0.6; return c; }();
        } else if (is_last) {
            vehicle.color = [](){ std_msgs::ColorRGBA c; c.r=0; c.g=0; c.b=1; c.a=0.6; return c; }();
        } else {
            vehicle.color = [](){ std_msgs::ColorRGBA c; c.r=1; c.g=0; c.b=0; c.a=0.1; return c; }();
        }
        vehicle_array.markers.emplace_back(vehicle);

        // --- 起点/终点的里程中心（后轴中心）用小球标出 ---
        if (is_first || is_last) {
            visualization_msgs::Marker axle;
            axle.header.frame_id = "world";
            axle.header.stamp = ros::Time::now();
            axle.type = visualization_msgs::Marker::SPHERE;
            axle.action = visualization_msgs::Marker::ADD;
            axle.id = marker_id++;
            axle.scale.x = axle.scale.y = axle.scale.z = 0.15;
            axle.pose.position.x = path[i].x();
            axle.pose.position.y = path[i].y();
            axle.pose.position.z = 0.02;
            axle.pose.orientation.w = 1.0;
            axle.color = vehicle.color;
            axle.color.a = 1.0;  // 小球完全不透明
            vehicle_array.markers.emplace_back(axle);
        }
    }

    vehicle_path_pub_.publish(vehicle_array);
}

void HybridAStarFlow::PublishSearchedTree(const VectorVec4d &searched_tree) {
    visualization_msgs::Marker tree_list;
    tree_list.header.frame_id = "world";
    tree_list.header.stamp = ros::Time::now();
    tree_list.type = visualization_msgs::Marker::LINE_LIST;
    tree_list.action = visualization_msgs::Marker::ADD;
    tree_list.ns = "searched_tree";
    tree_list.scale.x = 0.02;

    tree_list.color.a = 1.0;
    tree_list.color.r = 0;
    tree_list.color.g = 0;
    tree_list.color.b = 0;

    tree_list.pose.orientation.w = 1.0;
    tree_list.pose.orientation.x = 0.0;
    tree_list.pose.orientation.y = 0.0;
    tree_list.pose.orientation.z = 0.0;

    geometry_msgs::Point point;
    for (const auto &i: searched_tree) {
        point.x = i.x();
        point.y = i.y();
        point.z = 0.0;
        tree_list.points.emplace_back(point);

        point.x = i.z();
        point.y = i.w();
        point.z = 0.0;
        tree_list.points.emplace_back(point);
    }

    searched_tree_pub_.publish(tree_list);
}