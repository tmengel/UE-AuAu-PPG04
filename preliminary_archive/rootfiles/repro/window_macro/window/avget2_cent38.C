#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent38()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1553.933,225.6143,8812.285);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent38_fx1159[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent38_fy1159[8] = { 29.36339, 128.9275, 854.0025, 2389.408, 4731.421, 7539.976, 10244.49, 5606.164 };
   Double_t g_avg_et2_cent38_fex1159[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent38_fey1159[8] = { 0.04451262, 0.2457423, 2.171354, 8.277009, 20.30902, 37.55083, 56.47148, 32.99273 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent38_fx1159,g_avg_et2_cent38_fy1159,g_avg_et2_cent38_fex1159,g_avg_et2_cent38_fey1159);
   gre->SetName("g_avg_et2_cent38");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent381159 = new TH1F("Graph_g_avg_et2_cent381159","Graph",100,0,185.8);
   Graph_g_avg_et2_cent381159->SetMinimum(1);
   Graph_g_avg_et2_cent381159->SetMaximum(8293.974);
   Graph_g_avg_et2_cent381159->SetDirectory(nullptr);
   Graph_g_avg_et2_cent381159->SetStats(0);
   Graph_g_avg_et2_cent381159->SetLineWidth(2);
   Graph_g_avg_et2_cent381159->SetMarkerStyle(20);
   Graph_g_avg_et2_cent381159->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent381159->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent381159->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent381159->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent381159->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent381159->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent381159->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent381159->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent381159->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent381159->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent381159->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent381159->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent381159->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent381159->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent381159->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent381159->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent381159->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent381159->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent381159->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent381159->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent381159);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"76-78%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
