#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent28()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-16148.64,225.6143,91515.64);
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
   
   Double_t g_avg_et2_cent28_fx1149[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent28_fy1149[8] = { 71.05811, 417.2027, 4067.699, 16659.67, 41983.29, 78302.2, 118721.4, 69007.39 };
   Double_t g_avg_et2_cent28_fex1149[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent28_fey1149[8] = { 0.128025, 0.9501074, 11.40193, 53.31422, 143.5167, 278.6352, 432.0257, 255.0561 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent28_fx1149,g_avg_et2_cent28_fy1149,g_avg_et2_cent28_fex1149,g_avg_et2_cent28_fey1149);
   gre->SetName("g_avg_et2_cent28");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent281149 = new TH1F("Graph_g_avg_et2_cent281149","Graph",100,0,185.8);
   Graph_g_avg_et2_cent281149->SetMinimum(1);
   Graph_g_avg_et2_cent281149->SetMaximum(86132.42);
   Graph_g_avg_et2_cent281149->SetDirectory(nullptr);
   Graph_g_avg_et2_cent281149->SetStats(0);
   Graph_g_avg_et2_cent281149->SetLineWidth(2);
   Graph_g_avg_et2_cent281149->SetMarkerStyle(20);
   Graph_g_avg_et2_cent281149->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent281149->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent281149->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent281149->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent281149->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent281149->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent281149->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent281149->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent281149->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent281149->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent281149->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent281149->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent281149->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent281149->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent281149->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent281149->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent281149->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent281149->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent281149->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent281149->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent281149);
   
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
      tex = new TLatex(0.19,0.75,"56-58%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
